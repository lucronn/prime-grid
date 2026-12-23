"""Verify the archived 75-bit T4 benchmark and completed P−1 complement slices."""
from hashlib import sha256
import json
from math import isfinite
import re
import sys
from unittest.mock import patch

import ledger
import launch
from launch import controller, here, m, prior, require


WIDTH = 65536
LIMIT = 16384
HISTORY = ledger.prev.interval(16 << 69, 17 << 69)
ORDER = (0, 1, 2, 2, 1, 0)
CURRENT = ORDER + (1, 2, 0, 0, 2, 1)


def read(path):
    return json.loads(path.read_bytes())


def session():
    budget = read(here/"budget.json")
    runtime, = budget["history"]
    release = runtime["release_meter"]
    require(budget["active"] is None and controller.transport.idle(release)
            and runtime["gpu"] == "T4" and 0 < runtime["peak_rate"] <= controller.ceiling,
            "unverified release")
    record = read(here/"result.json")
    require(runtime["started"] < record["timestamp"] <= runtime["released"],
            "capture outside session")
    require(controller.hashes(launch.inputs()) == record["sources"] == runtime["sources"],
            "source hashes changed")
    report = record["report"]
    if report is None:
        status = "partial"
    elif "error" in report:
        # A timed-out driver can still have flushed complete slices. Keep
        # their local capture digest distinct from a final remote digest.
        require("subprocess.TimeoutExpired:" in report["error"]
                and "['./run', '0', '16']" in report["error"], "CUDA driver failed")
        status = "timeout"
    else:
        require(report["sources"] == record["sources"]
                and report["digest"] == sha256(record["text"].encode()).hexdigest()
                and 0 < report["seconds"] < runtime["released"]-runtime["started"],
                "incomplete CUDA report")
        status = "verified"
    return record, budget, release, status


def reference():
    previous = read(prior/"audit.json")
    require(previous["result_sha256"] == m.digest(prior/"result.json")
            and previous["upper"] == 1 << 74 and previous["last"]+1 == ledger.interval(0)[0]
            and previous["p"] == m.p == ledger.P and not previous["hits"], "changed prior coverage")
    sample, = [row for row in previous["timing"] if row["window"] == "representative"
               and row["width"] == WIDTH and row["limit"] == LIMIT]
    require((sample["first"], sample["last"]) == HISTORY and sample["powers"] == 114133320
            and not sample["hits"], "different historical sample")
    return sample


def parse(lines, first, last, subset=None):
    if subset is None:
        _, _, blocks, positions, max_m = ledger.lookup(first, last, WIDTH)
    else:
        blocks, positions, max_m = subset
    plan = dict(blocks=blocks, positions=positions, max_m=max_m, block_width=WIDTH)

    def exceptions(lo, hi):
        return ledger.lookup(lo, hi, WIDTH)[:2]

    for line in lines:
        if line.startswith(("sample ", "paired ", "known ", "exceptions ")):
            seconds = float(re.search(r" seconds=(\S+)", line)[1])
            require(isfinite(seconds) and seconds > 0, "nonpositive or nonfinite duration")
    mode = "sample" if subset else "band"
    with patch.object(m, "schedule", lambda lo, hi: plan), patch.object(m, "exceptions", exceptions):
        return m.parse(lines, mode, first, last)


def benchmark(rows, name, order, bounds, subset):
    first, last = bounds
    require(next(rows) == "window " + name, "wrong window")
    times = [[], [], []]
    reference_run = None
    for mode in order:
        require(next(rows) == f"mode {mode}", "wrong benchmark order")
        sample, line = next(rows), next(rows)
        require(sample.startswith("sample ") and line.startswith("bench "), "missing benchmark")
        parsed = parse([f"interval first={first} last={last}", sample,
                        line.replace("bench ", "paired ", 1)], first, last, subset)
        duration, = parsed.pop("times")
        if reference_run is None:
            reference_run = parsed
        require(parsed == reference_run, "repeated timings disagree on schedule, samples or divisors")
        times[mode].append(duration)
    totals = [sum(group) for group in times]
    modes = [dict(mode=i, times=group, total=totals[i], speedup=totals[0]/totals[i])
             for i, group in enumerate(times)]
    return dict(**reference_run, modes=modes, fastest=totals.index(min(totals)))


def compare(rows):
    old = reference()
    history = benchmark(rows, "historical", ORDER, HISTORY, ledger.historical(WIDTH))
    require(history["powers"] == old["powers"] and history["gmp_checks"] == old["sampled"]
            and history["blocks"] == old["blocks"] and history["positions"] == old["positions"]
            and not history["divisors"], "historical benchmark differs")
    current = benchmark(rows, "current", CURRENT, ledger.interval(0), ledger.representative(WIDTH))
    selected = current["fastest"]
    require(next(rows) == f"selected {selected}", "selection differs from current timing")
    return dict(historical=history, current=current), selected


def slices(rows, complete_report, subset_hits):
    known = [next(rows) for _ in m.cases]
    positions = sum(i+1 for i in (0, 31, 32, 255, 256, WIDTH-32, WIDTH-1))
    require(len(known) == 8 and all(f"positions={positions}" in line.split() for line in known),
            "wrong control offsets")
    checks = sum(int(re.search(r" powers=(\d+)", line)[1]) for line in known)
    parts, hits = [], []
    for row in rows:
        i = len(parts)
        require(i < 16 and not hits and row == f"slice {i}", "unexpected slice")
        block = []
        for line in rows:
            if line.startswith("done "):
                break
            require(not line.startswith("slice "), "missing slice completion")
            block.append(line)
        else:
            # A time-limited capture may end before the next done line.
            require(not complete_report, "unfinished slice in final report")
            break
        tag, index, wall = line.split()
        require(tag == "done" and int(index) == i, "incorrect completion")
        lo, hi = ledger.interval(i)
        require((lo, hi) == m.controls.interval((16+i) << 70, (17+i) << 70),
                "slice boundary mismatch")
        item = parse(known + block, lo, hi)
        sampled = item.pop("gmp_checks") - checks
        count = item["exceptions"]
        expected = (count+996)//997
        require(f"checked={expected}" in block[-4].split() and sampled > expected,
                "wrong exception or host sample count")
        item.update(sampled=sampled, wall=float(wall))
        require(isfinite(item["wall"]) and item["wall"] >= item["times"][0], "bad wall time")
        if i == 0:
            paired = {2*m.p*int(k)+1 for k in re.findall(r" k=(\d+)", block[-1])}
            require(set(subset_hits) <= paired, "subset divisor missing")
        parts.append(item)
        hits.extend(item["divisors"])
    require(parts and (hits or len(parts) == 16 or not complete_report), "unexpected stop")
    return parts, hits, checks


def evaluate():
    record, budget, release, status = session()
    rows = iter(record["text"].splitlines())
    timing, selected = compare(rows)
    parts, hits, checks = slices(rows, status == "verified", timing["current"]["divisors"])
    first, last = parts[0]["first"], parts[-1]["last"]
    upper = (16+len(parts)) << 70
    require((first, last) == m.controls.interval(1 << 74, upper), "interval mismatch")
    require(all(pow(2, m.p, q) == 1 and (q-1) % (2*m.p) == 0 for q in hits), "bad divisor")
    totals = {key: sum(part[key] for part in parts)
              for key in ("positions", "blocks", "powers", "exceptions", "sampled", "wall")}
    totals["loop"] = sum(part["times"][0] for part in parts)
    totals["all_powers"] = totals["powers"] + totals["exceptions"]
    if status == "verified":
        require(totals["wall"] <= record["report"]["seconds"], "invalid aggregate duration")
    speeds = {name: [item["speedup"] for item in run["modes"]] for name, run in timing.items()}
    return dict(p=m.p, previous_sha256=m.digest(prior/"audit.json"),
                result_sha256=m.digest(here/"result.json"), ledger_sha256=ledger.EXPECTED,
                first=first, last=last, upper=upper, controls=len(m.cases), checks=checks,
                timing=timing, speedups=speeds, selected=dict(depth=LIMIT, width=WIDTH, mode=selected),
                slices=parts, totals=totals, hits=hits, report_status=status,
                estimated_units=budget["elapsed_estimate"], rate=release["rate"], assignments=release["count"])


if __name__ == "__main__":
    require(sys.argv[1:] in ([], ["--record"]), "usage: verify.py [--record]")
    result = evaluate()
    path = here/"audit.json"
    if sys.argv[1:]:
        with path.open("x") as stream:
            json.dump(result, stream, indent=2, allow_nan=False)
            stream.write("\n")
    require(result == read(path), "evidence changed")
    print({key: value for key, value in result.items() if key not in ("timing", "slices")})
