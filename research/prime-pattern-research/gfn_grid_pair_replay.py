"""Verify a matched T4 grid-pair receipt, then price both phases together."""

from argparse import ArgumentParser
from collections import Counter
from contextlib import redirect_stdout
from decimal import Decimal as D
from hashlib import sha256
import json
from statistics import mean

from gfn_bits import verified_odd
import gfn_grid_pair_t4 as trial
from gfn_grid_price import evaluate
import gfn_packed_schedule as packed
from gfn_prepare import L
from mersenne_guarded_replay import RACE


# Pin the sorted filename -> SHA256 map for the two generated payloads.
SOURCES = {
    "high": "f641c842d5287fd0d5aa1ca5df3f8468f370b3a5b3928edb533d7b3b4b5d1d9d",
    "low": "f24fb1843352698f576a987a223031d52d184c2506d535448dde260dc6c72260",
}


def heads(clipped, doubled):
    value = verified_odd(clipped, L)
    first = int(value >> (value.bit_length()-413))
    del value
    value, _ = packed.exponent(doubled)
    return first, int(value >> (value.bit_length()-413))


def measurements(report, prefixes):
    lines = iter(report["trial"].splitlines())
    d, other = report["odd"], report["packed"]
    assert next(lines) == f"DEVICE Tesla T4 7.5 D {d} {other} W 3"
    for grid, head in enumerate(prefixes):
        assert next(lines) == f"START {grid} {head >> 384:08X} GMP 0 27 28 COPY FIELD PARITY"
    assert report["trial_stderr"].splitlines() == ["Invalid field or parity at digit 0"]*4
    rows, orders = [], []
    for i in range(8):
        tag, step, order, clipped, doubled, *fields = next(lines).split()
        assert tag == "MATCH" and int(step) == 28+48*(i+1)
        expected = ("0132", "1203", "2310", "3021")[i%4]
        if (i >= 4) ^ bool(report["reverse"]):
            expected = expected[::-1]
        assert order == expected
        orders.append(order)
        for head, bits in zip(prefixes, (clipped, doubled), strict=True):
            word = (head >> (336-48*i)) & ((1 << 48)-1)
            assert bits == f"{word:012X}"
        times = tuple(map(D, fields))
        assert len(times) == 8 and all(t.is_finite() and t > 0 for t in times)
        rows.append(times)
    assert next(lines) == "PASS GRID PAIR" and next(lines, None) is None
    for half in (orders[:4], orders[4:]):
        assert all(set(column) == set("0123") for column in zip(*half, strict=True))
        adjacent = Counter(row[i:i+2] for row in half for i in range(3))
        assert len(adjacent) == 12
    assert 48*sum(map(sum, rows))/1000 <= D(str(report["trial_seconds"]))
    return tuple(zip(*rows, strict=True))


def replay(point, attempt):
    config = trial.configuration(point)
    runner = trial.gfn_t4.supervisor(config)
    folder = runner.latest(RACE/("cuda-"+config.name), attempt)
    with redirect_stdout(None):
        report = trial.gfn_t4.inspect_run(folder, runner)
    assert sha256(json.dumps(report["source"], sort_keys=True).encode()).hexdigest() == SOURCES[point]
    prefixes = heads(report["odd"], report["packed"])
    results = measurements(report, prefixes)
    ledger = json.loads((folder/"budget.json").read_bytes())
    receipt, = ledger["history"]
    print(point, attempt, receipt["report_sha256"])
    print("Lease, build, trial, meter checks, CU metered and estimated",
          round(receipt["released"]-receipt["started"], 3), report["build_seconds"],
          report["trial_seconds"], len(receipt.get("meter_checks", [])),
          ledger["metered"], ledger["elapsed_estimate"])
    for name, row in zip(("clipped mixed", "clipped plain", "packed mixed", "packed plain"),
                         results[:4], strict=True):
        print(name, "mean and peak ms", round(mean(row), 7), max(row))
    for name, i, j in (("clipped plain/mixed", 1, 0), ("packed plain/mixed", 3, 2),
                       ("packed/clipped mixed", 2, 0), ("packed/clipped plain", 3, 1)):
        print(name, "change % halves and pooled", *(round(100*(sum(results[i][s])/sum(results[j][s])-1), 5)
              for s in (slice(0, 4), slice(4, 8), slice(0, 8))))
    return results[:4]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("high")
    parser.add_argument("--low")
    args = parser.parse_args()
    runs = [replay("high", args.high)]
    passed = evaluate(runs)
    print("Replication gate", passed)
    if args.low:
        if not passed:
            parser.error("first input missed the replication gate")
        runs.append(replay("low", args.low))
        print("Replicated savings gate", evaluate(runs))
