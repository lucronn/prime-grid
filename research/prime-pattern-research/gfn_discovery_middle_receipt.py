"""Audit a matched original, mixed and padded T4 trial and price its phase rates."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from itertools import permutations
import re

from gfn_discovery_middle_rates import campaigns
from gfn_discovery_middle_trial import Trial
import gfn_discovery_shift_pair_receipt as pair
from gfn_discovery_shift_receipt import exponent_head, rates
import gfn_ring_chain_replay as chain

MANIFEST = "b282bc1df2ebd5a20a3ae315e570f6dcb09fd455039b688ef267185aade9175d"


def native(build):
    records = pair.native_properties(build)
    expected = [
        ("_ZN14pair_transform6detail6middleE", 80, 16384),
        ("_ZN14pair_transform5mixed6middleE", 80, 16384),
        ("_ZN14pair_transform6padded6middleE", 80, 17408),
    ]
    for bit, a in enumerate((1, 3)):
        expected.extend([
            (f"_ZN14pair_transform6detail7columnsILb{bit}EEE", 64, 32768),
            (f"_ZN4ring8pipelineILi{a}EEE", 64, 0),
            (f"_ZN11direct_exit5carryILi{a}EEE", 128, 7168),
        ])
    for symbol, cap, shared in expected:
        kernel, = [record for record in records if record[0].startswith(symbol)]
        registers = int(kernel[4])
        assert 0 < registers <= cap
        values = re.findall(r"(\d+) bytes smem\b", kernel[5])
        assert (values or ["0"]) == [str(shared)]
        print(symbol, "registers", registers, "shared", shared)
    assert sum("7compare" in record[0] for record in records) == 1


def measurements(report, head):
    return pair.measurements(report, head, oracle_count=3, success=Trial.success)


def score(rows, cases):
    def phase_rates(arm):
        renamed = [chain.Slice(row.cycle, row.phase, row.order, row.steps, {"R": row.times[arm]})
                   for row in rows]
        print("R denotes", arm)
        return rates(renamed)

    control = phase_rates("F")
    results = {}
    for arm, other in (("R", "X"), ("X", "R")):
        print("Testing", arm, "as R against integrated original C and D")
        relative = chain.evaluate(pair.project(rows, arm, other))
        observed = phase_rates(arm)
        within = True
        for case in cases:
            for label, rate, baseline in zip(("mean", "adverse"), observed, control, strict=True):
                years = case.years(*rate)
                reference = case.years(*baseline)
                print(arm, case.density, label, "years, matched saving %, speedup, margin",
                      round(years, 6), round(100*(1-years/reference), 6),
                      round(reference/years, 9), round(case.cap-years, 6))
                within &= years < min(case.cap, reference)
        results[arm] = (relative, relative and within)
    print("Relative and campaign gates for replication only", results)
    return results


def synthetic(head, m, p):
    """Create only an in-memory timing fixture, without a lease or source receipt."""
    lines = ["DEVICE Tesla T4 7.5 40 1", *(["ORACLE 23068672"]*3),
             "CHAIN START 1AE8B74B 28 23068672 5"]
    for cycle in range(6):
        for phase in ("PM" if cycle%2 else "MP"):
            lines.append(f"SENSOR {cycle} {int(phase == 'P')} 1395 65")
            steps = 33 if phase == "M" else 32
            for part, order in enumerate(pair.ORDERS[(cycle+2)%4]):
                offset = steps*(6*cycle+part)
                triples = head[29+offset:29+offset+steps].count("1") if phase == "M" else 0
                times = (D("6.6"), m if phase == "M" else p, D("6.61"), D("6.4"))
                values = " ".join(str(t*steps) for t in times)
                lines.append(f"CHAIN {cycle} {phase} {part} {order} {offset} {steps} {triples} {values}")
    lines.extend(["CHAIN END 72 1188 1152 216", Trial.success])
    return dict(trial="\n".join(lines), trial_seconds=80, trial_stderr="")


def self_check():
    from gfn_warp_replay import source_manifest
    from gfn_discovery_shift_pair import orders

    hashes, digest = source_manifest(Trial)
    assert digest == MANIFEST and set(hashes) == set(Trial.files)
    raw = re.findall('"([CRDX]{4})"', orders())
    assert raw == [s for group in pair.ORDERS for s in group]
    assert sorted(raw) == sorted("".join(s) for s in permutations(pair.ARMS))
    head = exponent_head()
    cases = campaigns()
    fixture = synthetic(head, D("6.1"), D("6.2"))
    with redirect_stdout(None):
        rows = measurements(fixture, head)
        assert score(rows, cases) == {"R": (True, True), "X": (True, False)}
        slow = synthetic(head, D("6.4"), D("6.0"))
        assert score(measurements(slow, head), cases)["R"] == (True, False)
        for arm in "RX":
            for bad in ("null", "drift", "order"):
                changed = []
                for row in rows:
                    times = row.times.copy()
                    if bad == "null":
                        times[arm] = times["C"]
                    if bad == "drift" and row.cycle >= 4:
                        times[arm] *= D("1.03")
                    if bad == "order" and row.order.index(arm) < row.order.index("C"):
                        times[arm] = times["C"]+1
                    changed.append(chain.Slice(row.cycle, row.phase, row.order, row.steps, times))
                assert score(changed, cases)[arm] == (False, False)
        broken = [dict(fixture, trial_seconds=1), dict(fixture, trial_stderr="bad")]
        for before, after in (("Tesla T4", "A100"), ("ORACLE 23068672\n", ""),
                              ("1AE8B74B", "1AE8B74A"), ("28 23068672 5", "28 23068672 4"),
                              ("1395 65", "0 65"), ("1395 65", "1395 121"),
                              ("CRDX", "XDRC"), (" 0 33 ", " 1 33 "),
                              ("CHAIN 3 P", "CHAIN 3 M"), ("CHAIN 2 M 2", "CHAIN 2 M 3"),
                              (" 217.8 ", " 0 "), (" 217.8 ", " NaN "),
                              (" 217.8 ", " -1 "), (" 217.8 ", " 1 2 "),
                              ("1188 1152 216", "1188 1152 215"), (Trial.success, "PASS SHIFT PAIR")):
            assert before in fixture["trial"]
            broken.append(dict(fixture, trial=fixture["trial"].replace(before, after, 1)))
        for damaged in broken:
            try:
                measurements(damaged, head)
            except (AssertionError, ValueError, StopIteration):
                continue
            raise AssertionError("damaged timing record accepted")
    print("Source manifest", digest, "orders", len(raw), "scored rows", len(rows),
          "rejected timing records", len(broken), "relative controls", 6)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable receipt checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("attempt", nargs="?", help="archive identifier, omit for synthetic checks")
    args = parser.parse_args()
    with localcontext() as context:
        context.prec = 60
        if args.attempt is None:
            self_check()
        else:
            report, head = pair.checked_trial(Trial, args.attempt, MANIFEST)
            native(report["build_stderr"])
            score(measurements(report, head), campaigns())
