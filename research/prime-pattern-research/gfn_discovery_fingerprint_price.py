"""Audit the two T4 screen trials and change only measured late-window prices."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from hashlib import sha256
import json

from flint import ctx

import gfn_discovery_fingerprint_depth as depth
import gfn_discovery_fingerprint_controls_t4 as controls
import gfn_discovery_fingerprint_optimum as optimum
from gfn_discovery_fingerprint_t4 import WIDTH, configuration, verify, windows
from gfn_discovery_parity_tariff import EARLY, MARGIN, YEAR
from mersenne_guarded_replay import RACE


RECEIPTS = (
    ("84ec4bf36e7a41a3aaa3a6f4314124e0",
     "0681aaefa41801bc10cbaf1f284fafefb3574c5ab9b5ba04091a7ca257b0ea4d"),
    ("360beb09240b449cabe1e42d01890e9c",
     "4b6981a566d6dde0bdbb8160e7b8ffe8b417a89dc4492106549fc304e50c0d67"),
)


def receipts():
    check_id = "174fd26539a84973b4b17c5a359ad4b0"
    check_file = RACE/("cuda-"+controls.Trial.name)/check_id/"report.json"
    assert sha256(check_file.read_bytes()).hexdigest() == (
        "ad0c75d21602f28f261f4a27a16f96c8c12bb43096f7386af6d9b599c622ac86")
    with redirect_stdout(None):
        controls.verify(check_id)
    starts = sorted(k for r in range(2) for _, k, _ in windows(r))
    assert len(starts) == 32 and min(y-x for x, y in zip(starts, starts[1:])) >= WIDTH
    durations = []
    trials = []
    for run, (attempt, expected) in enumerate(RECEIPTS):
        trial = configuration(run)
        folder = RACE/("cuda-"+trial.name)/attempt
        raw = (folder/"report.json").read_bytes()
        assert sha256(raw).hexdigest() == expected
        with redirect_stdout(None):
            result = verify(trial, attempt, run)
        assert result["passed"] and result["wins"] == 32
        trials.append(result)
        # Reconstruct comparisons from the displayed nanoseconds. Match
        # starts rather than trusting the ordering of repeated records.
        pairs = {k: ([], []) for _, k, _ in windows(run)}
        validated = set()
        for line in json.loads(raw)["trial"].splitlines():
            if not line.startswith("TRIAL "):
                continue
            row = line.split()
            if int(row[3]) == 8192:
                key = int(row[1]), int(row[4])
                assert row[:-1] == controls.original_rows()[key] and key not in validated
                validated.add(key)
            start = int(row[2])
            if start in pairs:
                assert int(row[3]) == WIDTH and int(row[8]) == 0
                pairs[start][int(row[4])].append(D(row[-1]))
        assert validated == controls.original_rows().keys()
        for before, after in pairs.values():
            assert len(before) == len(after) == 2 and max(after) < min(before)
        totals = tuple(sum(sum(p[arm]) for p in pairs.values()) for arm in (0, 1))
        assert totals == result["totals"]
        ratios = [(totals[1]-sum(b))/(totals[0]-sum(a)) for a, b in pairs.values()]
        slowest = max(max(b)/min(a) for a, b in pairs.values())
        print("Run, pooled saving %, slowest vs fastest, omitted-window ratios", run,
              round(100*(1-result["ratio"]), 6), *(round(x, 9) for x in (slowest, min(ratios), max(ratios))))
        durations.extend(pairs.values())

    total = [sum(sum(p[i]) for p in durations) for i in (0, 1)]
    ratio = total[1]/total[0]
    setup = max(depth.SETUP, *(r["setup"] for r in trials))
    cached, observed = (max(r["peaks"][i] for r in trials) for i in (0, 1))
    warm = max(r["inclusive"][1] for r in trials)
    worst = max(max(r["ratios"].values()) for r in trials)
    rate = max(observed, depth.RATE*max(r["ratio"] for r in trials))
    grouped = max(rate, depth.RATE*worst)
    print("Combined cached, fingerprint seconds, saving %, speedup", *total,
          round(100*(1-ratio), 8), round(1/ratio, 9))
    print("Setup seconds, historical × pooled ms, cached, fingerprint, grouped, warm ms", setup,
          *(round(1000*x, 9) for x in (depth.RATE*ratio, cached, rate, grouped, warm)))
    return setup, cached, rate, grouped, warm


def bill(plan, rate, setup):
    """Cross-check the reported late-window cost by summing each batch and reserve."""
    priced = plan.costs(rate, setup, True)
    windows_late = plan.windows-EARLY
    full, partial = divmod(windows_late, 64)
    base_seconds = D(86400)+(full+int(partial>0))*setup
    window_seconds = rate*windows_late
    for i, cost in enumerate(priced):
        fixed = plan.base if i < 2 else plan.slow
        extra = (base_seconds+window_seconds*MARGIN**(2+i%2))/YEAR
        assert abs(cost-fixed-extra) < D("1e-46")
    return priced


def exact_work(keys, ranks, density, windows, target):
    """Recover both arithmetic charges before taking the larger campaign bill."""
    jobs, grants, score = optimum.quota(windows, target, density)
    limits = depth.prefix.limits(jobs)
    last = depth.SCHEDULES[density, depth.WINDOWS][1]
    limits[-1] = (limits[-1][0], last)
    survival = D(".489") if windows == depth.WINDOWS else D(".48")
    previous = filled = 0
    for count, rank in limits:
        filled += count
        assert previous < rank <= len(keys) and rank in ranks
        assert survival*rank >= filled+depth.blocks.MARGIN
        previous = rank
    assert filled == jobs
    sums = depth.blocks.ceilings(keys, limits)
    work = tuple(depth.blocks.amount(value, jobs) for value in sums)
    case = depth.blocks.depth.budget(density, jobs, grants, EARLY, depth.prefix.FEES)
    return case, work, score


def exact_plan(keys, ranks, density, windows, target):
    """Compute both price sums on actual ordered 42-bit survivors at a sampled final rank."""
    case, work, score = exact_work(keys, ranks, density, windows, target)
    samples = D(86400)*(1+int((windows << 22) > depth.LOW))/YEAR
    costs = []
    for factor in (D(1), D("1.05")):
        charges = depth.blocks.bill(case, work, depth.prefix.STEPS, extra=True, slowdown=factor)
        costs.append(max(charges)+samples)
    return depth.Plan("replay", windows, case.jobs, case.starts, score, *costs)


def check_selection(keys, ranks, menu, target, price, warm, setup, grouped):
    chosen = min(menu, key=lambda p: bill(p, price, setup)[0])
    exact = []
    for upper in menu:
        plan = exact_plan(keys, ranks, D(1), upper.windows, target)
        assert (plan.jobs, plan.grants, plan.score) == (upper.jobs, upper.grants, upper.score)
        assert plan.base <= upper.base and plan.slow <= upper.slow
        exact.append(plan)
    best = min(exact, key=lambda p: bill(p, price, setup)[0])
    assert best.windows == chosen.windows
    print("All sampled nominal cutoffs replayed, largest excess of interpolated price",
          round(max(a.base-b.base for a, b in zip(menu, exact, strict=True)), 9))
    for plan in sorted(exact, key=lambda p: bill(p, price, setup)[0])[:3]:
        print("Replayed nominal leading cutoffs, jobs, years", round(optimum.BITS(plan.windows), 9),
              plan.jobs, round(bill(plan, price, setup)[0], 6))
    for density in depth.PREFIXES:
        fixed = exact_plan(keys, ranks, density, depth.WINDOWS, target)
        plan = exact_plan(keys, ranks, density, chosen.windows, target)
        prior = bill(fixed, depth.RATE, depth.SETUP)
        actual = bill(plan, price, setup)
        worst = bill(plan, warm, setup)
        assert actual[0] < prior[0]*D(".999")
        assert all(x < y for x, y in zip(worst, prior, strict=True))
        print("Replayed yield, jobs, grants, score, prices", density, plan.jobs,
              plan.grants, round(plan.score, 15), *(round(x, 6) for x in actual))
        print("Saved years, %, combined stress, warm combined stress, speedup",
              round(prior[0]-actual[0], 6), round(100*(1-actual[0]/prior[0]), 6),
              round(prior[3]-actual[3], 6), round(prior[3]-worst[3], 6),
              round(prior[0]/actual[0], 9))
        if density == 1:
            savings = bill(fixed, price, setup)[0]-actual[0]
            extra = (plan.windows-fixed.windows)*MARGIN**2/YEAR
            print("Depth-only saving, tie ms at common new rate, warm-inclusive years",
                  round(savings, 6), round(1000*(price+savings/extra), 6), round(worst[0], 6))
            print("Replayed price with maximum grouped ratio and an extra warmup per batch",
                  *(round(bill(plan, r, fee)[0], 6) for r, fee in
                    ((grouped, setup), (price, setup+warm))))


def report(replay):
    setup, cached, rate, grouped, warm = receipts()
    if replay:
        depth.supply()
    with redirect_stdout(None):
        ranks = {rank for n, _, _ in depth.prefix.quotas().values()
                 for _, rank in depth.prefix.limits(n)}
        keys = depth.prefix.inventory()[-1] if replay else None
    assert len(ranks) == 22
    menu, target = optimum.plans()
    assert len(menu) == 14
    nominal = menu[0]
    print("Matched delivery target", round(target, 18))
    for density in depth.PREFIXES:
        with redirect_stdout(None):
            fixed = depth.schedule(density, depth.WINDOWS, target, ranks, keys)
            extended = depth.schedule(density, depth.EXTENDED, target, ranks, keys)
        prior = bill(fixed, depth.RATE, depth.SETUP)
        if density == 1:
            assert prior == bill(nominal, depth.RATE, depth.SETUP)
            assert round(prior[0], 6) == D("95750.485438")
        print("Yield and prior nominal, stressed years", density,
              round(prior[0], 6), round(prior[-1], 6))
        for plan in (fixed, extended):
            matched = bill(plan, cached, setup)
            proposal = bill(plan, rate, setup)
            savings = tuple(x-y for x, y in zip(prior, proposal, strict=True))
            assert all(s > 0 for s in savings)
            assert all(x < y for x, y in zip(proposal, matched, strict=True))
            assert proposal[0] <= prior[0]*D(".999")
            print("Windows, jobs, retries, delivery", plan.windows, plan.jobs, plan.grants,
                  round(plan.score, 15))
            print("Fresh cached, replacement, combined stress", *(round(x, 6)
                  for x in (matched[0], proposal[0], proposal[3])))
            print("Saved years vs prior, same-depth fresh cached, prior %, speedup",
                  round(savings[0], 6), round(matched[0]-proposal[0], 6),
                  round(100*savings[0]/prior[0], 6), round(prior[0]/proposal[0], 9))
            for label, risk_rate, fee in (("grouped", grouped, setup), ("warm", warm, setup),
                                          ("one warmup per batch", rate, setup+warm)):
                result = bill(plan, risk_rate, fee)
                print(label, "nominal, stressed, savings vs prior", *(round(x, 6)
                      for x in (result[0], result[3], prior[0]-result[0], prior[3]-result[3])))
                if plan is fixed:
                    assert all(x < y for x, y in zip(result, prior, strict=True))

    old = bill(nominal, depth.RATE, depth.SETUP)
    fixed = bill(nominal, rate, setup)
    print("Nominal cutoff sensitivities, values are upper bills")
    chosen = min(menu, key=lambda p: bill(p, rate, setup)[0])
    for price in (rate, grouped, warm):
        for index in (0, 3):
            def cost(plan):
                return bill(plan, price, setup)[index]

            best = min(menu, key=cost)
            print("Rate ms, stress index, optimum bits, windows, jobs, grants, score, years, saving vs prior, fixed",
                  round(1000*price, 6), index, round(optimum.BITS(best.windows), 9), best.windows,
                  best.jobs, best.grants, round(best.score, 15), round(cost(best), 6),
                  round(old[index]-cost(best), 6), round(cost(nominal)-cost(best), 6))
            print("At nominally selected cutoff, years and savings vs prior", round(cost(chosen), 6),
                  round(old[index]-cost(chosen), 6))
    print("Extra reduction vs replacing the screen alone",
          round(fixed[0]-bill(chosen, rate, setup)[0], 6))
    print("One extra ms per late window in years at fixed depth",
          round((nominal.windows-EARLY)*MARGIN**2/(1000*YEAR), 6))
    if replay:
        check_selection(keys, ranks, menu, target, rate, warm, setup, grouped)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable receipt and billing checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--replay", action="store_true", help="Recompute the 42-bit sums and supply bound")
    args = parser.parse_args()
    with localcontext() as prec, ctx.workprec(224):
        prec.prec = 60
        report(args.replay)
