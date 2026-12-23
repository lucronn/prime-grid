"""Offline check. Run nice -n 15 python3 -B stage.py [--record] in this folder."""
import json
from math import lcm, prod
from pathlib import Path
from statistics import mean
from subprocess import check_output
import sys
from tempfile import TemporaryDirectory

from endpoints import CHECKS, HERE, FACTOR, check, fetch, path, small


def controls(executable):
    payload = bytearray()
    facts = {}
    for n in CHECKS:
        raw = path(n).read_bytes()
        end, info = small(n, raw)
        factors = list(map(int, info["number"].split("/")[1:]))
        facts[n] = factors
        width = info["width"]
        start = info["offset"] + width
        mid = raw[start:start+width]
        for factor in factors:
            check(pow(2, 1 << n, factor) == factor-1, "bad published divisor")
            for t, value in [(1 << (n-1), int.from_bytes(mid, "little")), (1 << n, end)]:
                check(pow(3, pow(2, t, factor-1), factor) == value % factor, "proof projection")
        payload.extend(mid)
        payload.extend(end.to_bytes(width, "little"))
    output = check_output([executable], input=payload, timeout=95).decode().splitlines()
    check(len(output) == len(CHECKS)*4, "incomplete stage benchmark")
    cases = {}
    for j, n in enumerate(CHECKS):
        rows = [line.split() for line in output[4*j:4*j+4]]
        check([r[4] for r in rows] == ["direct", "archive", "archive", "direct"], "order")
        check(all(r[:4] == rows[0][:4] and r[6:] == rows[0][6:] for r in rows), "different runs")
        _, index, bound, bits, _, _, word, factor = rows[0]
        e = lcm(*range(1, int(bound)+1)) << (n+1)
        check(int(index) == n and int(bits) == e.bit_length(), "wrong stage")
        found = prod(q for q in facts[n] if pow(3, e, q) == 1)
        check(int(factor) == found, "review unexpected factor")
        times = {key: [float(r[5]) for r in rows if r[4] == key] for key in ("direct", "archive")}
        check(all(t > 0 for ts in times.values() for t in ts), "bad timing")
        cases[str(n)] = dict(B1=int(bound), bits=e.bit_length(), low=int(word), gcd=found,
                             seconds=times, ratio=mean(times["direct"])/mean(times["archive"]))
    return cases


def schedules(executable):
    saved = json.loads((HERE/"endpoints.json").read_bytes())
    check(path(29).exists() and fetch(29) == saved["29"], "endpoint changed")
    lines = check_output([executable, "plan"], timeout=60, text=True).splitlines()
    plans = {}
    for num, line in zip((1, 2, 4), lines, strict=True):
        prefix, *data = line.split()
        bound, bits, count, squares, products, table_bytes = map(int, data)
        check(prefix == "plan" and count == num and bound == 460_000_000, "wrong schedule")
        check(squares == (1<<29)//count + count and table_bytes == count*(1<<30), "bad costs")
        plans[str(count)] = dict(B1=bound, direct_squares=bits-1, squares=squares,
                                 products=products, table_bytes=table_bytes,
                                 modeled_ratio={str(weight): (bits-1)/(squares+weight*products)
                                                for weight in (1, 1.5, 2)})
    records = [1, 0, 8, 7]
    projections = {str(i): pow(3, pow(2, j*(1<<27), FACTOR-1), FACTOR)
                   for j, i in enumerate(records, 1)}
    check(saved["29"]["factor_residue"] == projections["7"], "wrong final record")
    return dict(checked_records=[7], predicted_mod_factor=projections, plans=plans)


def stable(report):
    return {**report, "controls": {n: {k: v for k, v in row.items() if k not in ("seconds","ratio")}
                                   for n, row in report["controls"].items()}}


if __name__ == "__main__":
    check(sys.argv[1:] in ([], ["--record"]), "expected --record or no arguments")
    with TemporaryDirectory() as tmp:
        exe = Path(tmp)/"stage"
        check_output(["clang++", "-O3", "-std=c++17", "-Wall", "-Wextra", "-isystem",
                      "/opt/homebrew/include", str(HERE/"stage.cpp"), "-L/opt/homebrew/lib",
                      "-lgmpxx", "-lgmp", "-o", exe])
        trials = controls(exe)
        for n, trial in trials.items():
            print(n, trial, flush=True)
        report = dict(controls=trials, F29=schedules(exe))
    print(report["F29"])
    output = HERE/"stage.json"
    if sys.argv[1:]:
        with output.open("x") as stream:
            json.dump(report, stream, indent=2)
            stream.write("\n")
    check(stable(report) == stable(json.loads(output.read_bytes())), "replay changed")
