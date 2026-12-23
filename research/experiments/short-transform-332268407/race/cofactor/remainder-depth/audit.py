"""Check PrimeNet's advertised factor depth and explicit intervals, offline."""
import csv
import gzip
import html
import json
import re
from collections import Counter, defaultdict
from math import log
from pathlib import Path


ROOT = Path(__file__).resolve().parent
SITE = "https://www.mersenne.org/"
RADIUS = 18000


def read(filename):
    return gzip.decompress((ROOT / (filename + ".gz")).read_bytes()).decode()


def history(filename, p):
    raw = read(filename).split("</nav>")[-1]
    text = " ".join(html.unescape(re.sub("<[^>]+>", " ", raw)).split())
    details = text.split("Details ")[1]
    assert details.startswith(f"{p:,}".replace(",", " "))
    factors = sorted(map(int, re.findall(r'mersenne\.ca/factor/(\d+)', raw)))
    assert factors and all(f > 1 and pow(2, p, f) == 1 for f in factors)
    return details, factors


def check_depth(p, expected, words):
    details, factors = history(f"M{p}.html", p)
    assert factors == sorted(expected), p
    assert any(word in details for word in words), p
    depth = int(re.search(r"Trial Factored to 2 (\d+)", details)[1])
    history_text = details.split("History Date User Type Result")[1]
    bands = re.findall(r"TF: (\d+)-(\d+)(\*?)", history_text)
    full = set()
    starred = set()
    for lo, hi, star in bands:
        (starred if star else full).update(range(int(lo), int(hi)))
    # A starred interval may have stopped early. Count only unstarred rows.
    assert full and full == set(range(min(full), depth)), p
    assert starred <= full, p
    return {
        "p": p,
        "url": f"{SITE}M{p}",
        "as_of_utc": re.search(r"Current time: (.*?) UTC", details)[1],
        "known_factor_bits": [f.bit_length() for f in factors],
        "explicit_start": min(full),
        "tf": depth,
        "starred_bands_repeated": len(starred),
        "has_pminus1_record": "F-PM1" in history_text,
        "has_ecm_table": "ECM Digits" in details,
    }


def csv_rows(filename):
    csv_text = re.search(r"<pre[^>]*>(.*?)</pre>", read(filename), re.I | re.S)[1]
    return [(int(row["Exponent"]), int(row["Factor"]))
            for row in csv.DictReader(csv_text.strip().splitlines())]


def neighborhood(p, limit, controls):
    # The long report is capped at 1,000 rows. Keep its lower half only.
    # Confirm exact agreement on the overlap with the uncapped upper half.
    first = csv_rows(f"factors-{p}.html")
    tail = csv_rows(f"tail-{p}.html")
    overlap = [row for row in first if row[0] > p]
    assert overlap and overlap == tail[:len(overlap)] and len(tail) < 1000
    rows = [row for row in first if row[0] <= p] + tail
    assert len(set(rows)) == len(rows)
    grouped = defaultdict(list)
    for exponent, factor in rows:
        assert abs(exponent - p) <= RADIUS and pow(2, exponent, factor) == 1
        grouped[exponent].append(factor)
    neighbors = [factors for exp, factors in grouped.items()
                 if exp != p and min(factors).bit_length() <= 47]
    sizes = Counter(q.bit_length() for factors in neighbors for q in factors
                    if 47 < q.bit_length() <= limit)
    examples = []
    for other in controls:
        details, factors = history(f"comparison-{other}.html", other)
        assert factors == sorted(grouped[other])
        assert f"TJAOI F Factor: {max(factors)}" in details
        examples.append({
            "url": f"{SITE}M{other}",
            "factor_bits": [q.bit_length() for q in factors],
            "tf_history": re.findall(r"TF: (\d+-\d+\*?)", details),
        })
    return {
        "target_excluded": p,
        "report_urls": [
            f"{SITE}report_factors/?exp_lo={lo}&exp_hi={p+RADIUS}&txt=1&dispdate=1"
            for lo in (p-RADIUS, p+1)
        ],
        "overlap_verified_rows": len(overlap),
        "neighbors_with_a_factor_of_at_most_47_bits": len(neighbors),
        "additional_factors_by_bit_length": dict(sorted(sizes.items())),
        "additional_factors": sum(sizes.values()),
        "rough_full_coverage_expectation": round(len(neighbors)*log(limit/47), 1),
        "nearby_examples": examples,
    }


def analyze():
    cf = ROOT.parent
    results = json.loads((cf / "summary.json").read_bytes())["results"]
    records = {row["p"]: row["factors"] for row in results}
    words = {row["p"]: {word for test in row["tests"] for word in test["published"]}
             for row in results}
    extras = json.loads((cf / "coverage.json").read_bytes())["extra_verified_cf"]
    assert len(records) == 30 and len(extras) == 5
    cofactor_rows = csv.DictReader((cf / "existing.csv").read_text().splitlines()[1:])
    for row in cofactor_rows:
        p = int(row["Exponent"])
        if p in extras:
            rows = csv.DictReader((cf / "reuse" / f"M{p}.csv").read_text().splitlines())
            records[p] = [int(item["Factor"]) for item in rows]
            words[p] = {row["Residue"]}
    assert len(records) == 35
    targets = [check_depth(p, records[p], words[p]) for p in sorted(records)]
    return {
        "target_count": len(targets),
        "tf_histogram": dict(sorted(Counter(r["tf"] for r in targets).items())),
        "updated_factor_lists": 0,
        "internal_gaps": 0,
        "starred_bands_repeated": sum(r["starred_bands_repeated"] for r in targets),
        "low_end": "Explicit intervals begin at 2^explicit_start. Earlier searches can lack interval records.",
        "nearby_evidence": "Counts use the heuristic integral of 1/t over bit lengths. They cannot certify coverage for any individual exponent.",
        "comparisons": [
            neighborhood(500000009, 67, [499991851, 500005841]),
            neighborhood(339589931, 68, [339590717]),
        ],
        "targets": targets,
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable the checks.")
    print(json.dumps(analyze(), indent=2))
