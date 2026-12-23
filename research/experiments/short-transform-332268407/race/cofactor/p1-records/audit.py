"""Replay the public PrimeNet and PRPLL checks from archived responses, offline."""
import csv
import gzip
import hashlib
import html
import json
import re
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REV = "a3e4c7eecf0c1b446b56da98e502aa6b432e788c"
CONTROL = 340125697
PRIMENET = "https://www.mersenne.org/"


def read(name):
    return gzip.decompress((ROOT / (name + ".gz")).read_bytes()).decode()


def source_check():
    tree = json.loads(read("tree.json"))
    assert tree["sha"] == REV and not tree["truncated"]
    blobs = {entry["path"]: entry["sha"] for entry in tree["tree"]}
    anchors = {
        "README.md": 21,
        "Makefile": 60,
        "CMakeLists.txt": 9,
        "src/CMakeLists.txt": 2,
        "src/main.cpp": 32,
        "src/Args.cpp": 124,
        "src/Worktodo.cpp": 68,
        "src/Task.cpp": 246,
        "src/Gpu.cpp": 2166,
        "pm1/pm1.cpp": 82,
    }
    src = {}
    for path in anchors:
        name = "src-CMakeLists.txt" if path == "src/CMakeLists.txt" else Path(path).name
        src[path] = read(name)
        raw = src[path].encode()
        header = f"blob {len(raw)}\0".encode()
        assert hashlib.sha1(header + raw).hexdigest() == blobs[path], path

    assert "task->execute(shared, instance)" in src["src/main.cpp"]
    assert "isPRP ? Task::PRP : Task::LL" in src["src/Worktodo.cpp"]
    assert "gpu->isPrimePRP(*this)" in src["src/Task.cpp"]
    assert "PRPState state = loadPRP(*getSaver())" in src["src/Gpu.cpp"]
    assert "Returns the probability of PM1" in src["pm1/pm1.cpp"]
    for path, body in src.items():
        if path not in ("README.md", "pm1/pm1.cpp"):
            assert not re.search(r"\b(?:pm1|p-1|pminus1|pfactor)", body, re.I), path
    return {
        "tree": tree["url"] + "?recursive=1",
        "sources": [f"https://github.com/preda/gpuowl/blob/{REV}/{path}#L{line}"
                    for path, line in anchors.items()],
        "finding": "The reported upstream PRP path has no mandatory P-1. The separate pm1 tool models probability.",
    }


def record_check():
    targets = set(json.loads((ROOT.parent / "yields.json").read_text())["targets"])
    low, high = min(targets), max(targets)
    query = f"exp_lo={low}&exp_hi={high}"
    effort = json.loads(read("effort.json"))
    bounds = {row["exponent"]: row for row in effort["results"]}
    assert len(bounds) == effort["result_count"]
    factors = read("factors.csv")
    pre = re.search(r"<pre[^>]*>(.*?)</pre>", factors, re.I | re.S)[1]
    rows = list(csv.DictReader(pre.strip().splitlines()))
    factored = set()
    for row in rows:
        exponent, factor = int(row["Exponent"]), int(row["Factor"])
        assert factor > 1 and pow(2, exponent, factor) == 1
        factored.add(exponent)

    # The simple effort report suppresses some known-factor exponents.
    # Verify that the two reports together cover every prime exponent.
    interval = set(range(low, high + 1))
    for divisor in range(2, int(high ** 0.5) + 1):
        first = low + (-low % divisor)
        interval.difference_update(range(first, high + 1, divisor))
    assert interval == factored | bounds.keys()
    assert not factored.intersection(targets | {CONTROL})

    title, *lines = read("prp.csv").splitlines()
    prps = list(csv.DictReader(lines))
    assert title == f"{len(prps)} Verified PRP test results"
    assert {int(row["Exponent"]) for row in prps} == targets | {CONTROL}
    assert len(prps) == len(targets) + 1
    dates = []
    for row in prps:
        exponent = int(row["Exponent"])
        assert row["Software"] == f"Windows64;PRPLL;v{REV[:7]}"
        page = read(f"history-{exponent}.html").split("</nav>")[-1]
        text = " ".join(html.unescape(re.sub(r"<[^>]+>", " ", page)).split())
        dates.append(re.search(r"Current time: (.*?) UTC", text)[1])
        assert "Composite: proven not-prime with PRP test" in text
        assert "Verified Certified Good" in text and row["Residue"] in text
        record = bounds[exponent]
        b1, b2 = record["Pm1_bound1"], record["Pm1_bound2"]
        if exponent == CONTROL:
            assert row["Date found"].startswith("2026-11-04")
            assert row["User name"] != "Kriesel"
            assert (b1, b2) == (2048000, 2072075940)
            assert f"2026-11-05 Kriesel NF-PM1 B1={b1}, B2={b2}" in text
        else:
            assert (record["no_factor_to_bits"], b1, b2) == (76, None, None)
            assert "No factors below 2 76" in text
            assert "P-1" not in text and "PM1" not in text

    return {
        "history_utc": [min(dates), max(dates)],
        "targets": sorted(targets),
        "range_prime_exponents": len(interval),
        "range_factor_rows_validated": len(rows),
        "target_known_factors": 0,
        "target_recorded_pm1": 0,
        "target_tf_bits": 76,
        "control": "M340125697 PRP on Nov 4, 2026. Another user submitted P-1 on Nov 5.",
        "limits": "Public records cannot rule out unreported work or a modified executable.",
        "reports": [
            f"{PRIMENET}report_exponent_simple/?{query}&faclim=1&json=1",
            f"{PRIMENET}report_factors/?{query}&txt=1&dispdate=1",
            f"{PRIMENET}report_prp/?{query}&txt=2",
            *[f"{PRIMENET}M{p}" for p in sorted(targets | {CONTROL})],
        ],
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so all checks execute.")
    results = {"primenet": record_check(), "prpll": source_check()}
    print(json.dumps(results, indent=2))
