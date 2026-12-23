"""Verify the high-S shift pilot offline and apply its matched chain comparisons."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from decimal import Decimal as D, ROUND_CEILING, localcontext
import json
import re

from flint import arb, ctx
import gmpy2 as mp

from gfn_discovery_direct_budget import ARMS, HIGH, PREMIUM, SPAN, fees, price
import gfn_ring_chain_replay as chain
import gfn_t4
from gfn_warp_replay import source_manifest


def exponent_head():
    """Recover the leading bits of the odd part without building the entire power."""
    power = (1 << 21)-2
    count = 29+1188
    bounds = []
    for direction in (mp.RoundDown, mp.RoundUp):
        with mp.context(precision=1344, round=direction):
            mantissa, shift = (mp.mpfr(HIGH)**power).as_mantissa_exp()
            width = mantissa.bit_length()
            bounds.append((int(width+shift), int(mantissa) >> (width-count)))
    length, leading = bounds[0]
    assert bounds[1] == bounds[0] and length == 313_882_284
    with ctx.workprec(1500):
        scaled = arb(HIGH)**power/arb(2)**(length-count)
        assert scaled.floor().unique_fmpz() == leading
    bits = f"{leading:b}"
    assert len(bits) == count and bits[29:].count("1") == 590
    return bits


def schedule(trial, folder, recorded, manifest):
    hashes, digest = source_manifest(trial)
    assert digest == manifest and hashes == recorded
    header = (folder/"source"/"shift_schedule.h").read_text()
    stored, = re.findall(r'constexpr char exponent_bits\[\]\s*=\s*"([01]+)"\s*;', header)
    head = exponent_head()
    assert stored == head
    print("Manifest", digest, "prefix", f"{int(head[:29], 2):08X}",
          "mixed triples", head[29:].count("1"), "scored", head[29+396:].count("1"))
    return head


def native(build):
    props = re.findall(
        r"Function properties for (\w+)\n\s*(\d+) bytes stack frame, "
        r"(\d+) bytes spill stores, (\d+) bytes spill loads\n[^\n]*Used (\d+) registers\b([^\n]*)",
        build)
    assert build.count("Function properties for ") == len(props) == len({p[0] for p in props}) == 8
    assert all(frame == stores == loads == "0" for _, frame, stores, loads, _, _ in props)
    for multiplier in (1, 3):
        symbol = f"_ZN4ring8pipelineILi{multiplier}EEE"
        kernel, = [p for p in props if p[0].startswith(symbol)]
        registers = int(kernel[4])
        assert 0 < registers <= 64
        assert "smem" not in kernel[5] or re.findall(r"(\d+) bytes smem\b", kernel[5]) == ["0"]
        print("Pipeline", multiplier, "registers", registers, "stack and spills zero")


def measurements(report, head):
    assert not report["trial_stderr"]
    lines = iter(report["trial"].splitlines())
    assert next(lines) == "DEVICE Tesla T4 7.5 40 1"
    assert next(lines) == "ORACLE 23068672"
    assert next(lines) == f"CHAIN START {int(head[:29], 2):08X} 28 23068672 4"
    bits = head[29:]
    rows, sensors = [], []
    for cycle in range(6):
        for phase in ("MP" if cycle%2 == 0 else "PM"):
            sample = next(lines).split()
            assert sample[:3] == ["SENSOR", str(cycle), str("MP".index(phase))]
            clock, temp = map(int, sample[3:])
            assert 1 <= clock <= 3000 and 0 <= temp <= 120
            sensors.append((clock, temp))
            steps = 33 if phase == "M" else 32
            for part in range(6):
                order = chain.ORDERS[(part+cycle)%6]
                offset = (6*cycle+part)*steps
                triples = bits[offset:offset+steps].count("1") if phase == "M" else 0
                line = next(lines).split()
                expected = f"CHAIN {cycle} {phase} {part} {order} {offset} {steps} {triples}"
                assert line[:8] == expected.split(), expected
                times = dict(zip(chain.ARMS, map(chain.positive, line[8:]), strict=True))
                times["F"] = min(times["C"], times["D"])
                rows.append(chain.Slice(cycle, phase, order, steps, times))
    assert list(lines) == ["CHAIN END 72 1188 1152 144", "PASS SHIFT CHAIN"]
    elapsed = sum(chain.total(rows, arm) for arm in chain.ARMS)
    assert elapsed <= 1000*chain.positive(str(report["trial_seconds"]))
    for start in (0, 2, 4):
        clocks, temps = zip(*sensors[2*start:2*start+4], strict=True)
        print("Rounds", start, start+1, "MHz", min(clocks), max(clocks), "°C", min(temps), max(temps))
    return [row for row in rows if row.cycle >= 2]


def rates(rows):
    """Collect phase means and worst scored round or half in ms per step."""
    pooled, upper = [], []
    for phase, group in chain.by_phase(rows):
        rounds = [[row for row in group if row.cycle == i] for i in range(2, 6)]
        assert all(len(part) == 6 for part in rounds)
        windows = [chain.total(part, "R")/sum(row.steps for row in part)
                   for part in (*rounds, *chain.halves(group))]
        print(phase, "R ms/step rounds 2–5, halves", *(round(rate, 9) for rate in windows))
        pooled.append(chain.total(group, "R")/sum(row.steps for row in group))
        upper.append(max(windows))
    print("Mean R ms/step M P", *(round(x, 12) for x in pooled))
    print("Upper R ms/step M P", *(round(x, 12) for x in upper))
    return pooled, upper


def sensitivity(rows):
    """Apply the full late fee and price all retry steps at the slower phase."""
    pooled, upper = rates(rows)
    year = D(price.YEAR)
    windows = int((D(2)**(price.DEPTH-44)).to_integral_value(rounding=ROUND_CEILING))
    bits = 44+D(windows).ln()/D(2).ln()
    screen = price.EARLY+(windows-(1 << 26))*price.FEE/year
    with redirect_stdout(None):
        mixed, primary, retry, fixed = fees()
        moment = price.fourth_ceiling(price.LIVE)
    for density, jobs, target, budget in ARMS:
        prob = price.PROBABILITY*density*bits
        score, starts, _ = price.supply_score(jobs, prob, moment)
        assert score-D("6e-37") >= target > price.supply_score(jobs-1, prob, moment)[0]
        other = screen+(jobs*primary+starts*retry+fixed+3*86400)/year
        nm, np, nr = jobs*mixed, jobs*price.PLAIN, PREMIUM*starts*SPAN
        limit = (budget-other)*1000*year/(nm+np+nr)
        print("Conditional density", density, "budget T4-years", budget,
              "break-even weighted ms/step", round(limit, 9))
        for label, (m, p) in (("mean", pooled), ("upper", upper)):
            cost = nm*m+np*p+nr*max(m, p)
            total = other+cost/(1000*year)
            print(label, "weighted ms/step, T4-years, margin",
                  round(cost/(nm+np+nr), 9), round(total, 6), round(budget-total, 6))


def replay(attempt, manifest):
    from gfn_discovery_shift_t4 import Trial

    runner = gfn_t4.supervisor(Trial)
    folder = runner.latest(chain.RACE/("cuda-"+Trial.name), attempt)
    with redirect_stdout(None):
        report = gfn_t4.inspect_run(folder, runner)
    ledger = json.loads((folder/"budget.json").read_bytes())
    receipt, = ledger["history"]
    assert receipt["zero_balance"] and ledger["metered"] == 0
    print(folder.name, "report", receipt["report_sha256"])
    print("Build, trial, received, released s", report["build_seconds"], report["trial_seconds"],
          receipt["received"]-receipt["started"], receipt["released"]-receipt["started"])
    print("Checks, peak rate, elapsed equivalent, metered CU", len(receipt["meter_checks"]),
          receipt["peak_rate"], ledger["elapsed_estimate"], ledger["metered"])
    head = schedule(Trial, folder, report["source"], manifest)
    native(report["build_stderr"])
    rows = measurements(report, head)
    with localcontext() as context:
        context.prec = 60
        passed = chain.evaluate(rows)
        sensitivity(rows)
    return passed


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable verification assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("attempt")
    parser.add_argument("--manifest", required=True, help="SHA256 of the sorted JSON source hash map")
    args = parser.parse_args()
    replay(args.attempt, args.manifest)
