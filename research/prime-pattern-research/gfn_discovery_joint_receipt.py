"""Verify combined interval comparisons and price them at the least favorable observed rates."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from hashlib import sha256
import json

from gfn_discovery_cadence_cost import F_PEAKS
from gfn_discovery_joint_t4 import configuration, parent
from gfn_discovery_skipped_price import price
from gfn_discovery_skipped_receipt import WRAPS, fixture, read, timing
import gfn_t4


MANIFESTS = {
    538: "1618a1ca262a3cd4b6843f115405c7dd8b5137bb14d9a06845b39bc4b161cbcb",
    484: "b916936195195b76109f3bdd576fdbcd0d40e4178374143f70a7bed053b737f0",
}
INTERVALS = (196_978, 682)
COUNTS = {538: (330_619_678, 2_097_151), 484: (328_310_587, 4_194_303)}
EXTREMES = ((313_318_141, 18_874_367), (330_727_760, 2_097_151))


def check_header(trial, header):
    if trial.identity["multiplier"] == 538:
        from gfn_discovery_continuous_receipt import check_prefix
        check_prefix(header)
    else:
        from gfn_discovery_joint_reference import check_header as independent
        independent(header)


def groups(phase):
    result = {"all": timing.ROUNDS, "early": range(4), "late": range(4, 8)}
    for arm in timing.ARMS:
        result[arm+" first"] = [i for i, order in enumerate(timing.ORDERS[phase]) if order[0]==arm]
    # BEGIN logs the warm-image index. WITNESS records its complementary wrap bit.
    for warm_index in range(2):
        result[f"warm {warm_index}"] = [
            i for i, w in enumerate(WRAPS) if (w ^ phase) == warm_index
        ]
    for i in timing.ROUNDS:
        result[f"omit {i}"] = [j for j in timing.ROUNDS if j!=i]
    return result


def savings(times, weights):
    s, k = (sum(w*t[i] for w, t in zip(weights, times, strict=True)) for i in range(2))
    return 100*(s-k)/s


def assess(d, parsed):
    rows, peaks, sensors, setup = parsed
    timing.validate(rows)
    clocks, temps = zip(*sensors, strict=True)
    print(d, "SM MHz and temperature limits", min(clocks), max(clocks), min(temps), max(temps))
    failures = []
    if len(sensors)!=48 or min(temps)<74:
        failures.append("hot boundaries")
    worst = [D(0), D(0)]
    rates = {arm: [] for arm in timing.ARMS}
    for p, steps in enumerate(timing.STEPS):
        for arm in timing.ARMS:
            rates[arm].append(max(max(rows[r,p,arm][:2]) for r in timing.ROUNDS)/steps)
    for clock, name in enumerate(("GPU", "host")):
        times = {}
        for p, steps in enumerate(timing.STEPS):
            split = groups(p)
            means = {g: tuple(sum(rows[r,p,a][clock] for r in indexes)/len(indexes)
                              for a in timing.ARMS) for g, indexes in split.items()}
            for g, (s, k) in means.items():
                times.setdefault(g, []).append((s, k))
                worst[p] = max(worst[p], k/s)
                if k>=s:
                    failures.append(f"{name} phase {p} loss {g}")
            drift = max(abs(x/y-1) for x, y in zip(means["late"], means["early"], strict=True))
            if drift > D(".02"):
                failures.append(f"{name} phase {p} drift")
            gains = [100*(s-k)/s for s, k in means.values()]
            wins = sum(rows[r,p,"K"][clock]<rows[r,p,"S"][clock] for r in timing.ROUNDS)
            print(name, p, "S/K ms/step, saving %, worst subgroup %, max drift %, paired wins",
                  *(round(x/steps, 8) for x in means["all"]), round(gains[0], 6),
                  round(min(gains), 6), round(100*drift, 6), wins)
        raw = savings(times["all"], (1, 1))
        changed = {g: savings(t, INTERVALS) for g, t in times.items()}
        weak = min(changed, key=changed.get)
        if raw<1 or changed[weak]<1:
            failures.append(f"{name} pooled or exposure under 1%")
        print(name, "pooled and eligible-interval %, weakest group and %", round(raw, 7),
              round(changed["all"], 7), weak, round(changed[weak], 7))
        print(name, "eligible % early late S-first K-first warm0 warm1 worst omission",
              *(round(x, 6) for x in list(changed.values())[1:7]),
              round(min(changed[f"omit {i}"] for i in timing.ROUNDS), 6))
        per_step = [(s/n, k/n) for (s,k),n in zip(times["all"], timing.STEPS, strict=True)]
        delta = sum((s-k)*n for (s,k),n in zip(times["all"], INTERVALS, strict=True))
        for counts in (COUNTS[d], *EXTREMES):
            standard = sum(n*s for n,(s,k) in zip(counts, per_step, strict=True))
            print(name, counts, "whole-primary hybrid and all-K %", round(100*delta/standard, 7),
                  round(savings(per_step, counts), 7))
    adjusted = dict(peaks)
    adjusted["K"] = tuple(map(max, zip(F_PEAKS, peaks["K"], strict=True)))
    print("Timing pass", not failures, *failures)
    return not failures, tuple(worst), rates, adjusted, setup


def load_report(trial, attempt, *, expected_manifest=None, parser=read):
    from mersenne_guarded_replay import RACE

    runner = gfn_t4.supervisor(trial)
    folder = runner.latest(RACE/("cuda-"+trial.name), attempt)
    with redirect_stdout(None):
        report = gfn_t4.inspect_run(folder, runner)
    ledger = json.loads((folder/"budget.json").read_bytes())
    receipt, = ledger["history"]
    d = trial.identity["multiplier"]
    digest = sha256(json.dumps(report["source"], sort_keys=True).encode()).hexdigest()
    if expected_manifest is None:
        expected_manifest = MANIFESTS[d]
    if digest != expected_manifest or receipt["zero_balance"] is not True or ledger["metered"] != 0:
        raise ValueError("unregistered sources or nonzero bill")
    print("Report", receipt["report_sha256"], "sources", digest)
    print("Meter checks, build, trial, receipt, release seconds", len(receipt["meter_checks"]),
          report["build_seconds"], report["trial_seconds"], receipt["received"]-receipt["started"],
          receipt["released"]-receipt["started"])
    check_header(trial, (folder/"source"/parent.HEADER).read_text())
    return parser(report, trial)


def price_inputs(results):
    def maxima(vectors):
        return tuple(map(max, zip(*vectors, strict=True)))

    _, ratios, rates, peaks, setup = zip(*results, strict=True)
    merged = [{a: maxima([v[a] for v in values]) for a in timing.ARMS} for values in (rates, peaks)]
    return maxima(ratios), *merged, max(setup)


def decide(results):
    passed = all(result[0] for result in results)
    cheaper = price(*price_inputs(results))
    print("Trials, timing, price, joint pass", len(results), passed, cheaper, passed and cheaper)
    return passed and cheaper


def verify(trial, attempt):
    with localcontext() as context:
        context.prec = 60
        return decide([assess(trial.identity["multiplier"], load_report(trial, attempt))])


def interval_differences(datasets):
    """Stress transfer of absolute elapsed savings separately from the ratio test."""
    for phase, label in enumerate(("mixed", "plain")):
        groups_for_phase = groups(phase).values()
        grouped = []
        paired = []
        for rows in datasets:
            for clock in (0, 1):
                differences = [
                    rows[r, phase, "S"][clock] - rows[r, phase, "K"][clock]
                    for r in timing.ROUNDS
                ]
                paired.extend(differences)
                for selected in groups_for_phase:
                    grouped.append(sum(differences[i] for i in selected) / len(selected))
        print(label, "minimum group and pair savings in ms per interval", min(grouped), min(paired))


def replication(first, second):
    from gfn_discovery_joint_coverage import extra_years

    with localcontext() as context:
        context.prec = 60
        parsed = {538: load_report(configuration(538), first),
                  484: load_report(configuration(484), second)}
        results = [assess(d, data) for d, data in parsed.items()]
        interval_differences([data[0] for data in parsed.values()])
        with redirect_stdout(None):
            individual = [decide([result]) for result in results]
        combined = decide(results)
        print("Independent passes 538, 484 and combined", *individual, combined)
        if all(individual) and combined:
            ratios, rates, _, _ = price_inputs(results)
            savings_by_density = extra_years(ratios, rates)
            for density, years in savings_by_density.items():
                print("Extra coverage, density and T4-years saved", density, round(years, 6))
            return True
        return False


def synthetic(d):
    trial = configuration(d)
    sample = fixture()
    lines = [f"JOINT {d} S 48 K 1"]
    for line in sample["trial"].splitlines()[:-1]:
        if line.startswith("CHECK LIVE COLD"):
            continue
        if line.startswith("RAW "):
            line = "PAIRED LIVE COLD "+line[4:-2]
        if d==484:
            line = line.replace("WITNESS 3284", "WITNESS 1212").replace("WITNESS 3292", "WITNESS 1220")
            line = line.replace("1999FB1F", "15E064A8").replace(" 799 ", " 800 ")
        lines.append(line)
    return dict(sample, **trial.identity, trial="\n".join([*lines,trial.success]))


def self_test():
    assert tuple(n*s for n,s in zip(INTERVALS,timing.STEPS,strict=True))==(312013152,1048234)
    with redirect_stdout(None):
        for d in COUNTS:
            trial = configuration(d)
            sample = synthetic(d)
            log = sample["trial"]
            parsed = read(sample, trial)
            good = assess(d, parsed)
            assert good[0] and decide([good,good])
            for old,new in (("S 48 K 1", "S 48 K 48"), ("PAIRED LIVE COLD 7 1", "RAW 7 1"),
                            ("JOINT "+str(d), "JOINT 500"), (" 1584 ", " 1585 "),
                            ("2097152 7","2097152 6"), ("WARM K 1", "WARM K 0"),
                            (trial.success,"PASS SKIPPED PARITY")):
                assert old in log
                try:
                    read(dict(sample, trial=log.replace(old,new,1)), trial)
                except ValueError:
                    continue
                raise AssertionError("accepted modified "+old)
            # Mixed falls just short despite a large plain win and a pooled pass.
            rows = dict(parsed[0])
            for r in timing.ROUNDS:
                key = r,0,"K"
                rows[key] = D(5650), D(5650), rows[key][2]
            assert not assess(d,(rows,*parsed[1:]))[0]
            for r in timing.ROUNDS:
                key = r,0,"K"
                ms = D(5660 if WRAPS[r] else 5590)
                rows[key] = ms,ms,rows[key][2]
            assert not assess(d,(rows,*parsed[1:]))[0]
    print("Both schedules, paired pricing, weighted and wrap controls, 14 altered reports passed")


if __name__ == "__main__":
    from argparse import ArgumentParser
    if not __debug__:
        raise RuntimeError("enable receipt checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--replication", nargs=2, metavar=("ATTEMPT538","ATTEMPT484"))
    args = cli.parse_args()
    if args.replication:
        replication(*args.replication)
    else:
        self_test()
