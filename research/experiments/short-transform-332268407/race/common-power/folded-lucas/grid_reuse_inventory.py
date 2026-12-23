"""Recheck whole-parent finish states and all indices in Keller’s 41 GFN series."""
from collections import defaultdict
from csv import DictReader
from hashlib import sha256
from html import unescape
from math import exp, expm1, fsum, log1p, prod
from pathlib import Path
from runpy import run_path
from time import process_time
import gzip
import json
import re

from flint import ctx, fmpz

RACE = Path(__file__).resolve().parents[2]
SCREEN = RACE / "broad-screen"
GFN = RACE / "gfn-archive"


def archived_tests():
    model = run_path(str(SCREEN / "rank.py"))
    archive = run_path(str(RACE / "cofactor/reuse/refresh-20261218/replay.py"))
    raw, _ = archive["restore"]()
    records = archive["records"]
    tests = defaultdict(set)
    efforts = {}
    parents, factors, verified, clean, full = (set() for _ in range(5))
    for test in ("prp", "ll", "prpcf"):
        if test != "prpcf":
            for row in DictReader(raw[f"tf-{test}.csv.gz"].decode().splitlines()):
                p = int(row["Exponent"])
                assert efforts.setdefault(p, row) == row
        for section, row in records(raw[f"all-{test}.csv.gz"]):
            p = int(row[0])
            parents.add(p)
            if test == "prpcf" or "Factored" in section:
                factors.add(p)
                continue
            if section.startswith("Bad") or (test == "prp" and row[5] == "0"):
                continue
            if test == "ll":
                target = 0
                code = row[5]
            else:
                assert row[5] in ("1", "4") and row[6] == "3"
                target = 1 if row[5] == "1" else 2**64 - 4
                code = row[7]
            word = row[3]
            assert re.fullmatch(r"[0-9A-F]{14}(__|[0-9A-F]{2})", word)
            assert any(a != "_" and a != b for a, b in zip(word, f"{target:016X}"))
            tests[p].add(test)
            if section.startswith("Verified"):
                verified.add(p)
            if code in ("", "00000000"):
                clean.add(p)
            if "_" not in word:
                full.add(p)

    assert all(fmpz(p).is_prime() and p > 3 for p in parents)
    assert tests.keys() == parents - factors
    assert tests.keys() - efforts.keys() == {1_000_000_007}
    assert (len(parents), len(factors), len(verified)) == (3535, 56, 2220)
    unverified = parents - factors - verified
    flagged = unverified - clean
    assert not flagged & full
    assert len(flagged) == 27 and len(verified - clean) == 42
    print("Parents, listed factor, verified, unverified, flagged only, verified flagged only",
          len(parents), len(factors), len(verified), len(unverified), len(flagged), len(verified - clean))
    print("Unverified partial words, PRP, LL",
          len(unverified - full), sum(tests[p] == {"prp"} for p in unverified),
          sum(tests[p] == {"ll"} for p in unverified))

    source = model["DATA"] / "pm1prob.c"
    digest = json.loads((source.parent / "effort-ranking.json").read_text())["pm1_source_sha256"]
    assert sha256(source.read_bytes()).hexdigest() == digest
    survive = model["pm1_model"](source)
    rates = {}
    for p in unverified:
        row = efforts[p]
        b = int(row["TF"])
        b1 = int(row["P-1 B1"] or 0)
        b2 = int(row["P-1 B2"] or b1)
        rates[p] = (b-1)/(model["GAMMA"]*p*survive(p, b, b1, b2))

    reference = json.loads((SCREEN / "cuda/report.json").read_bytes())["trials"][0]
    seconds = [float(s) for s in re.findall(r"SECONDS \d+ ([.\d]+)", reference["log"])]
    assert len(seconds) == 2
    step = sum(seconds)/4096
    for group in (flagged, unverified):
        estimate = fsum(rates[p] for p in group)
        chance = -expm1(fsum(log1p(-rates[p]) for p in group))
        work = sum(p-2 for p in group)*step/(86400*365)
        print("Reruns, expected, chance, T4-year proxy", len(group), estimate, chance, work)
    print("Flagged exponent range", min(flagged), max(flagged))


def factor_rows(first):
    factors = defaultdict(list)
    audit = json.loads((GFN / "audit.json").read_text())
    for source in ("OriginalGFNs.html", "GFNfacs.html"):
        raw = gzip.decompress((GFN / (source + ".gz")).read_bytes())
        assert sha256(raw).hexdigest() == audit["sources"][source]["sha256"]
        table, = re.findall(r"<pre\b[^>]*>(.*?)</pre>", raw.decode("latin1"), re.I | re.S)
        for text in unescape(re.sub("<[^>]+>", "", table)).splitlines():
            row = text.split()
            if len(row) < 3 or not all(s.isdigit() for s in row[:3]):
                continue
            a, b, m = map(int, row[:3])
            if a > 12:
                continue  # continuation of a long coefficient at a low index
            if m < first[a, b]:
                continue
            k, n = map(int, row[3:5])
            assert k > 0 and k % 2 == 1 and n > m
            factors[a, b, m].append((k, n))
    return factors


def all_heights():
    first = run_path(str(GFN / "audit.py"))["family"]()
    assert len(first) == 41
    for pair, m in first.items():
        leading = 4 if pair == (8, 1) else pair[0]
        assert leading ** (1 << (m-27)) >= 6
    rows = factor_rows(first)
    max_bits, offset, total, checked = 0, 0, 0, 0
    primes = set()
    for (a, b, m), group in rows.items():
        assert len(group) == len(set(group))
        bits = [n + k.bit_length() for k, n in group]
        assert sum(bits) <= 10*(m+1)
        max_bits = max(max_bits, max(bits))
        offset = max(offset, max(bits)-m)
        total += len(group)
        if m > 70:
            continue
        terms = [(k << n) + 1 for k, n in group]
        assert all(fmpz(q).is_prime() for q in terms)
        primes.update(terms)
        d = prod(terms)
        power = 1 << m
        if (a, b) == (8, 1):
            x = pow(2, power, d)
            assert (x*x - x + 1) % d == 0
        else:
            assert (pow(a, power, d) + pow(b, power, d)) % d == 0
        checked += len(terms)
    assert (len(rows), total, max_bits, offset) == (12763, 13525, 20267503, 57)
    print("Listed heights, entries, max bits, max excess", len(rows), total, max_bits, offset)
    print("Through m=70, incidences, distinct primes", checked, len(primes))
    for j in range(3):
        sets = [rows.get((a, b, m+j), []) for (a, b), m in first.items()]
        print("Offset, positions with divisors, divisors", j, sum(map(bool, sets)), sum(map(len, sets)))

    # The lower bound on log2 of each possible final quotient grows as 2^j.
    lower = 5*(1 << 26) - 1 - 290
    gamma = 0.5772156649015329
    union = len(first)*exp(gamma)*2*(28 + 64 + 1)/lower
    assert union < 0.0000405
    print("All-height model union", union)
    print("Sensitivity to added bits to reach 0.5 by union bound",
          0.5*lower/(2*len(first)*exp(gamma)) - 29)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    archived_tests()
    all_heights()
    print("CPU seconds", process_time()-start)
