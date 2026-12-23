"""Offline replay of the 74-bit T4 transcript, schedule counts and kernel selection."""

from hashlib import sha256
import json
from math import isfinite
import re
import sys
from unittest.mock import patch

import launch
from launch import counts, controller, here, interval, m, prior, require


WIDTHS = (8192, 32768, 65536)
LIMITS = (8192, 16384, 32768)
WINDOW = 5_500_000_000


def historical_counts():
    """Recover the original two overlapping power counts from the earlier CUDA run."""
    path = here.parent / "cuda/result.json"
    record = json.loads(path.read_bytes())
    audit = json.loads(path.with_name("audit.json").read_bytes())
    require(m.digest(path) == audit["sha256"] and
            sha256(record["text"].encode()).hexdigest() == record["report"]["digest"],
            "changed historical CUDA transcript")
    rows = record["text"].splitlines()
    expected = {}
    for i, line in enumerate(rows):
        if line not in ("limit 8192", "limit 16384"):
            continue
        limit = int(line.split()[1])
        require(limit not in expected and i >= 2 and rows[i-1].startswith("timed "),
                "missing historical CUDA measurement")
        result = parse([f"interval first={m.window[0]} last={m.window[1]}", rows[i-2],
                        rows[i-1].replace("timed ", "paired ", 1)], "sample", *m.window, 8192)
        require(not result["divisors"], "unexpected historical factor")
        expected[limit] = result["powers"]
    require(expected == {8192: 108315120, 16384: 92582269}, "historical CUDA counts differ")
    return expected


def parse(lines, mode, first, last, width, representative=False):
    """Bind the shared transcript parser to this block width and schedule."""
    if representative:
        require((first, last) == interval(0) and mode == "sample", "wrong subset interval")
        blocks, positions, max_m = counts.representative(width)
    else:
        _, _, blocks, positions, max_m = counts.lookup(first, last, width)
    plan = dict(blocks=blocks, positions=positions, max_m=max_m, block_width=width)

    def exceptions(lo, hi):
        return counts.lookup(lo, hi, width)[:2]

    with patch.object(m, "schedule", lambda lo, hi: plan), patch.object(m, "exceptions", exceptions):
        result = m.parse(lines, mode, first, last)
    require(all(isfinite(x) for x in result["times"]), "nonfinite kernel timing")
    return result


def benchmarks(rows, name, first, last, expected):
    results = []
    for limit in LIMITS:
        samples = {}
        timings = {}
        reference = None
        for width in WIDTHS + WIDTHS[::-1]:
            require(next(rows) == f"config limit={limit} width={width}", "wrong benchmark order")
            if width not in samples:
                sample = next(rows)
                require(sample.startswith("sample "), "missing host sample")
                samples[width] = sample
            line = next(rows)
            require(line.startswith("bench "), "missing timed benchmark")
            result = parse([f"interval first={first} last={last}", samples[width],
                            line.replace("bench ", "paired ", 1)], "sample", first, last, width,
                           representative=name == "representative")
            signature = (result["positions"], result["powers"], result["divisors"])
            if reference is None:
                reference = signature
            require(signature == reference, "different positions, powers or factors across block widths")
            if width not in timings:
                timings[width] = dict(window=name, first=first, last=last, limit=limit, width=width,
                                      blocks=result["blocks"], positions=result["positions"],
                                      powers=result["powers"], hits=result["divisors"],
                                      sampled=result["gmp_checks"], times=[])
            timings[width]["times"].append(result["times"][0])
        if name == "historical" and limit in expected:
            require(reference[1] == expected[limit] and not reference[2], "historical powers differ")
        for item in timings.values():
            require(len(item["times"]) == 2, "missing timing repeat")
            item["total"] = sum(item["times"])
            item["speedup_at_depth"] = sum(timings[8192]["times"]) / item["total"]
            results.append(item)
    require(all(item["hits"] == results[0]["hits"] for item in results), "different hits across limits")
    return results


def compare(rows):
    first, last = interval(0)
    require(m.window[1] - m.window[0] + 1 == WINDOW, "historical window length")
    expected = historical_counts()
    timings = []
    improvements = {}
    for name, lo, hi in (("historical", *m.window), ("new", first, first + WINDOW - 1),
                         ("representative", first, last)):
        runs = benchmarks(rows, name, lo, hi, expected)
        timings.extend(runs)
        best = min(runs, key=lambda r: r["total"])
        fastest_old_width = min(r["total"] for r in runs if r["width"] == 8192)
        improvements[name] = dict(depth=best["limit"], width=best["width"],
                                  vs_8192_depth_8192_width=runs[0]["total"] / best["total"],
                                  vs_fastest_8192_width=fastest_old_width / best["total"],
                                  vs_same_depth=best["speedup_at_depth"])
    selected = improvements["representative"]
    limit, width = selected["depth"], selected["width"]
    require(next(rows) == f"selected {limit} {width}", "selection differs from representative times")
    return timings, improvements, limit, width


def evaluate():
    bundle = launch.inputs()
    ledger = json.loads((here / "budget.json").read_bytes())
    runtime, = ledger["history"]
    release = runtime["release_meter"]
    require(ledger["active"] is None and controller.transport.idle(release)
            and runtime["gpu"] == "T4" and 0 < runtime["peak_rate"] <= controller.ceiling,
            "release not verified")
    record = json.loads((here / "result.json").read_bytes())
    report = record["report"]
    require(controller.hashes(bundle) == record["sources"] == runtime["sources"], "changed program")
    if report is not None:
        require(report["sources"] == record["sources"] and
                report["digest"] == sha256(record["text"].encode()).hexdigest(), "incomplete report")
    rows = iter(record["text"].splitlines())
    timings, improvements, limit, width = compare(rows)
    known = [next(rows) for _ in m.cases]
    offsets = (0, 31, 32, 255, 256, width-32, width-1)
    positions = sum(offset + 1 for offset in offsets)
    require(len(known) == 8 and all(f"positions={positions}" in line.split() for line in known),
            "known control offsets differ")
    checks = sum(int(re.search(r" powers=(\d+)", line)[1]) for line in known)
    parts = []
    hits = []
    for row in rows:
        i = len(parts)
        require(i < 16 and not hits and row == f"slice {i}", "noncontiguous intervals")
        block = []
        for line in rows:
            if not line.startswith("done "):
                block.append(line)
                continue
            require(line.startswith(f"done {i} ") and len(line.split()) == 3, "incorrect completion")
            lo, hi = interval(i)
            require((lo, hi) == m.controls.interval((16+i) << 69, (17+i) << 69), "slice boundaries")
            values = parse(known + block, "band", lo, hi, width)
            values["sampled"] = values.pop("gmp_checks") - checks
            values["wall"] = float(line.split()[2])
            require(values["sampled"] > 0 and isfinite(values["wall"]) and
                    values["wall"] >= values["times"][0], "invalid samples")
            if i == 0:
                paired = sorted({2*m.p*int(k)+1 for k in re.findall(r" k=(\d+)", block[-1])})
                window_hits = [q for q in paired if (q-1)//(2*m.p) < lo + WINDOW]
                require(all(t["hits"] == window_hits for t in timings if t["window"] == "new"),
                        "new window differs from paired scan")
                require(all(set(t["hits"]) <= set(values["divisors"]) for t in timings
                            if t["window"] == "representative"), "subset divisor missing")
            parts.append(values)
            hits.extend(values["divisors"])
            break
        else:
            require(report is None, "unfinished slice in completed report")
    require(parts and (hits or len(parts) == 16 or report is None), "unexpected stop")
    first, last = parts[0]["first"], parts[-1]["last"]
    upper = (16+len(parts)) << 69
    require((first, last) == m.controls.interval(1 << 73, upper), "interval mismatch")
    require(all(pow(2, m.p, q) == 1 and (q-1) % (2*m.p) == 0 for q in hits), "incorrect divisor")
    totals = {key: sum(part[key] for part in parts)
              for key in ("positions", "blocks", "powers", "exceptions", "sampled", "wall")}
    totals["loop"] = sum(part["times"][0] for part in parts)
    totals["all_powers"] = totals["powers"] + totals["exceptions"]
    return dict(p=m.p, previous_sha256=m.digest(prior / "audit.json"),
                result_sha256=m.digest(here / "result.json"), first=first, last=last, upper=upper,
                controls=len(known), checks=checks, timing=timings, speedups=improvements,
                selected=dict(depth=limit, width=width), slices=parts, totals=totals, hits=hits,
                estimated_units=ledger["elapsed_estimate"], rate=release["rate"], assignments=release["count"])


if __name__ == "__main__":
    require(sys.argv[1:] in ([], ["--record"]), "usage: verify.py [--record]")
    result = evaluate()
    if sys.argv[1:]:
        with (here / "audit.json").open("x") as stream:
            json.dump(result, stream, indent=2)
            stream.write("\n")
    require(result == json.loads((here / "audit.json").read_bytes()), "evidence changed")
    print({key: value for key, value in result.items() if key not in ("timing", "slices")})
