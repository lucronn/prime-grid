"""Verify a d=484 T4 receipt and test the relative and campaign gates for replication."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from decimal import Decimal, InvalidOperation, localcontext
import json
import re

import gmpy2 as mp

import gfn_discovery_parity_schedule as schedule
import gfn_discovery_parity_rates as rates
import gfn_discovery_shift_receipt as shift
import gfn_ring_chain_replay as chain
import gfn_t4
from gfn_warp_replay import source_manifest


def check_header(header):
    """Enclose the unrearranged benchmark exponent independently in MPFR."""
    p = schedule.plan()
    assert p.d == 484 and p.radix == 484*p.s
    divisor = 2*p.s**2*11**11
    bounds = []
    for rounding in (mp.RoundDown, mp.RoundUp):
        with mp.context(precision=1408, round=rounding):
            exponent = mp.mpfr(p.radix)**(1 << 21)/divisor
            mantissa, shift_bits = exponent.as_mantissa_exp()
            width = mantissa.bit_length()
            assert width+shift_bits == 328_310_587+4_194_303+1
            bounds.append(int(mantissa) >> (width-1217))
    assert bounds[0] == bounds[1]
    head = bin(bounds[0])[2:]
    recorded, = re.findall(r'constexpr char exponent_bits\[\]\s*=\s*"([01]+)"\s*;', header)
    assert recorded == head == schedule.exponent_head(p)
    assert int(head[:29], 2) == 0x15E064A8 and head[29:].count("1") == 604

    values, = re.findall(r"constexpr U witness\[\]\s*=\s*\{([^{}]+)\}\s*;", header)
    parity, = re.findall(r"constexpr uint8_t witness_parity\s*=\s*([01])\s*;", header)
    last = -3*p.s
    assert int(parity) == last & 1
    for word, (q, _, _, scale) in zip(map(int, values.split(",")), p.fields, strict=True):
        assert 0 <= word < q and word*pow(scale, -1, q) % q == last % q
    print("Exponent bits", len(head), "prefix", hex(int(head[:29], 2)),
          "mixed triples", head[29:].count("1"), "scored", head[29+396:].count("1"))
    return head


def measurements(report, head):
    """Check both oracles, damage probes and every chronological CRD slice."""
    assert not report["trial_stderr"]
    lines = iter(report["trial"].splitlines())
    assert next(lines) == "DEVICE Tesla T4 7.5 40 1"
    for _ in range(2):
        assert next(lines) == "ORACLE 23068672 2097152 262144"
    assert next(lines) == "WITNESS 1212 1"
    assert next(lines) == "WITNESS 1220 0"
    assert next(lines) == f"CHAIN START {int(head[:29], 2):08X} 28 23068672 2097152 7"
    bits = head[29:]
    rows, sensors = [], []
    cursor = {"M": 0, "P": 0}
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
                offset = cursor[phase]
                triples = bits[offset:offset+steps].count("1") if phase == "M" else 0
                line = next(lines).split()
                expected = f"CHAIN {cycle} {phase} {part} {order} {offset} {steps} {triples}"
                assert line[:8] == expected.split(), expected
                times = dict(zip(chain.ARMS, map(chain.positive, line[8:]), strict=True))
                times["F"] = min(times["C"], times["D"])
                rows.append(chain.Slice(cycle, phase, order, steps, times))
                cursor[phase] += steps
    assert cursor == {"M": 1188, "P": 1152}
    assert list(lines) == ["CHAIN END 72 1188 1152 144", "PASS PARITY CHAIN"]
    elapsed = sum(chain.total(rows, arm) for arm in chain.ARMS)
    assert elapsed <= 1000*chain.positive(str(report["trial_seconds"]))
    for start in (0, 2, 4):
        clocks, temps = zip(*sensors[2*start:2*start+4], strict=True)
        print("Rounds", start, start+1, "MHz", min(clocks), max(clocks), "°C", min(temps), max(temps))
    return [row for row in rows if row.cycle >= 2]


def evaluate(report, header):
    head = check_header(header)
    shift.native(report["build_stderr"])
    with localcontext() as context:
        context.prec = 60
        rows = measurements(report, head)
        print("Standalone comparison, relative timing gate only")
        passed = chain.evaluate(rows)
        pooled, upper = shift.rates(rows)
    return pooled, upper, passed


def replay(attempt, manifest):
    """Return pooled and adverse [mixed, plain] ms/step, then the CRD decision."""
    if not __debug__:
        raise RuntimeError("enable receipt assertions")
    from gfn_discovery_parity_t4 import Trial

    runner = gfn_t4.supervisor(Trial)
    folder = runner.latest(chain.RACE/("cuda-"+Trial.name), attempt)
    with redirect_stdout(None):
        report = gfn_t4.inspect_run(folder, runner)
    ledger = json.loads((folder/"budget.json").read_bytes())
    receipt, = ledger["history"]
    assert receipt["zero_balance"] and ledger["metered"] == 0
    hashes, digest = source_manifest(Trial)
    assert digest == manifest and hashes == report["source"]
    print(folder.name, "manifest", digest, "report", receipt["report_sha256"])
    print("Build, trial, received, released s", report["build_seconds"], report["trial_seconds"],
          receipt["received"]-receipt["started"], receipt["released"]-receipt["started"])
    print("Checks, peak rate, elapsed equivalent, metered CU", len(receipt["meter_checks"]),
          receipt["peak_rate"], ledger["elapsed_estimate"], ledger["metered"])
    return evaluate(report, (folder/"source"/"parity_schedule.h").read_text())


def decision(result, data):
    with localcontext() as context:
        context.prec = 60
        if not rates.pilot(data, *result):
            raise SystemExit("Parity pilot failed the timing or campaign gate")


def self_test():
    """Use known rates with an unequal warmup and a faster first scored half."""
    header = schedule.schedule()
    head = check_header(header)
    symbols = [f"_ZN4ring8pipelineILi{a}EEEvPj" for a in (1, 3)]+[f"helper{i}" for i in range(6)]
    build = "".join(f"Function properties for {name}\n0 bytes stack frame, 0 bytes spill stores, "
                    "0 bytes spill loads\nUsed 64 registers, 0 bytes smem\n" for name in symbols)
    lines = ["DEVICE Tesla T4 7.5 40 1", "ORACLE 23068672 2097152 262144",
             "ORACLE 23068672 2097152 262144", "WITNESS 1212 1", "WITNESS 1220 0",
             "CHAIN START 15E064A8 28 23068672 2097152 7"]
    orders = "CRD CDR RCD RDC DCR DRC".split()
    for cycle in range(6):
        for phase_id in (cycle%2, 1-cycle%2):
            phase = "MP"[phase_id]
            steps = 33-phase_id
            lines.append(f"SENSOR {cycle} {phase_id} 1590 64")
            rate = (8000, 6100, 6120)[cycle//2]+50*phase_id
            for part in range(6):
                offset = (cycle*6+part)*steps
                triples = 0 if phase_id else head[29+offset:29+offset+steps].count("1")
                order = orders[(cycle+part)%6]
                times = " ".join(str(Decimal(x*steps)/1000) for x in (6500, rate, 6501))
                lines.append(f"CHAIN {cycle} {phase} {part} {order} {offset} {steps} {triples} {times}")
    lines.extend(["CHAIN END 72 1188 1152 144", "PASS PARITY CHAIN"])
    report = dict(trial="\n".join(lines), trial_stderr="", trial_seconds=55, build_stderr=build)

    def reject(function, *args):
        try:
            function(*args)
        except (AssertionError, InvalidOperation, ValueError, StopIteration):
            return
        raise RuntimeError("accepted invalid parity receipt")

    data = rates.inputs()
    with redirect_stdout(None):
        pooled, upper, passed = evaluate(report, header)
        assert passed and pooled == [Decimal("6.11"), Decimal("6.16")]
        assert upper == [Decimal("6.12"), Decimal("6.17")]
        decision((pooled, upper, passed), data)
        reject(check_header, header.replace(head, head[:-1]+str(1-int(head[-1]))))
        reject(check_header, header.replace("witness_parity = 1", "witness_parity = 0"))
        for token in ("stack frame", "spill stores", "spill loads", "smem"):
            reject(shift.native, build.replace("0 bytes "+token, "4 bytes "+token, 1))
        reject(shift.native, build.replace("64 registers", "65 registers", 1))
        reject(shift.native, build+build)
        reject(measurements, dict(report, trial_stderr="error"), head)
        reject(measurements, dict(report, trial_seconds=40), head)
        for old, new in (("ORACLE 23068672 2097152 262144\n", ""), ("2097152 7", "2097152 6"),
                         ("262144", "0"), ("WITNESS 1212 1", "WITNESS 1212 0"),
                         ("WITNESS 1220 0\n", ""),
                         ("SENSOR 0 0", "SENSOR 0 1"), ("1590 64", "1590 121"),
                         ("0 CRD 0 33", "0 DRC 0 33"), ("0 CRD 0 33", "0 CRD 1 33"),
                         (" 264 ", " NaN "), (" 264 ", " 0 "), (" 264 ", " 1 2 "),
                         ("1152 144", "1152 143"), ("PASS PARITY CHAIN", "PASS SHIFT CHAIN")):
            reject(measurements, dict(report, trial=report["trial"].replace(old, new, 1)), head)
        bad = dict(report, trial=report["trial"].replace(" 201.96 ", " 212.52 "))
        drift = evaluate(bad, header)
        assert not drift[2]
        # The cooperative arm beats both controls, but exceeds the absolute budget.
        changed = report["trial"]
        for steps, delta in ((33, 0), (32, 50)):
            for ms in (6100, 6120):
                before = str(Decimal((ms+delta)*steps)/1000)
                after = str(Decimal((ms+240+delta)*steps)/1000)
                changed = changed.replace(f" {before} ", f" {after} ")
        over = evaluate(dict(report, trial=changed), header)
        assert over[2] and over[0] == [Decimal("6.35"), Decimal("6.40")]
        for rejected in (drift, over):
            try:
                decision(rejected, data)
            except SystemExit as error:
                assert error.code
            else:
                raise RuntimeError("rejected pilot returned success")
    print("Synthetic receipt passed, 24 damaged inputs, drift and budget overrun rejected")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable receipt assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("attempt", nargs="?", help="archived attempt ID")
    parser.add_argument("--manifest", help="pinned SHA256 of the sorted JSON source hash map")
    parser.add_argument("--self-test", action="store_true", help="check the parser on synthetic data")
    args = parser.parse_args()
    if args.self_test and not (args.attempt or args.manifest):
        self_test()
    elif not args.self_test and args.attempt and args.manifest:
        result = replay(args.attempt, args.manifest)
        decision(result, rates.inputs())
    else:
        parser.error("provide ATTEMPT --manifest SHA256 or --self-test")
