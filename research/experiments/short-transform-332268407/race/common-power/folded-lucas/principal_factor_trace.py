"""Compare a cyclic trace, a single modular power per exponent, and direct factor tests."""

from collections import defaultdict
import csv
import json
from math import gcd, lcm
from pathlib import Path
import sys
from time import process_time

from flint import fmpz, nmod_mat

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]/"cofactor/reuse/refresh-20261217"))
from catalogue import ARCHIVE, HERE as SNAPSHOT, reports, snapshot


def trace(n, terms, bits):
    """Direct cyclic carries. No GCD, factorization or order calculation."""
    coefficients = [1]
    for j in terms:
        coefficients = [a + b for a, b in zip(coefficients + [0]*j,
                                                [0]*j + coefficients, strict=True)]
    size = len(coefficients)
    entries = [coefficients[2*b-a] if 0 <= 2*b-a < size else 0
               for a in range(size) for b in range(size)]
    result = nmod_mat(size, size, entries, 1 << bits)**n
    return sum(int(result[j, j]) for j in range(size)) % (1 << bits)


def small():
    """Verify the full trace with an explicit finite-group sum over M residues."""
    examples = [(1,), (1, 3, 5, 9), (3, 7, 9, 21), (7, 7, 21), (1, 23, 89)]
    count = 0
    for terms in examples:
        for n in range(3, 13):
            m = 2**n - 1
            exact, remainder = divmod(sum(1 << (n*sum(j*u % m == 0 for j in terms))
                                          for u in range(m)), m)
            assert remainder == 0 and trace(n, terms, 50) == exact % (1 << 50)
            covered = sum(any(j*u % m == 0 for j in terms) for u in range(m))
            assert (exact - 1 - covered) % (1 << n) == 0
            assert (exact - 2)//2 % 2 == (gcd(m, lcm(*terms)) - 1)//2 % 2
            count += 1
    assert trace(11, (1, 23), 11) - 1 == 23
    assert trace(11, (1, 23, 89), 11) - 1 == 111
    print("direct matrices", count, "M11 covered counts", 23, 111)


def records():
    raw = reports(json.loads((SNAPSHOT/"sparse.json").read_bytes()))
    parents = set(snapshot.lines(raw["all-prpcf.csv.gz"]))
    for kind in ("prp", "ll"):
        parents.update(snapshot.factor_status(raw[f"all-{kind}.csv.gz"]))
    files = [folder/f"M{p}.csv" for p in parents for folder in (ARCHIVE, SNAPSHOT.parent)]
    files.append(SNAPSHOT/"recent.csv")
    pairs = set()
    for path in files:
        if path.is_file():
            for row in csv.DictReader(path.read_text().splitlines()):
                pairs.add((int(row["Exponent"]), int(row["Factor"])))
    assert len(pairs) == 409
    grouped = defaultdict(set)
    for p, q in sorted(pairs):
        assert (q-1) % (2*p) == 0 and pow(2, p, q) == 1
        grouped[p].add(q)
    return grouped


def windows(p, labels, width):
    """Reveal the aligned block of k, then add its neighboring block as a control."""
    indices = {(q-1)//(2*p*width) for q in labels}
    indices.update(i ^ 1 for i in list(indices))
    return [1 + 2*p*k for i in sorted(indices)
            for k in range(max(1, i*width), (i+1)*width)]


def batched(p, terms):
    """One power of 2 for every term in the union of blocks at a given p."""
    levels = [list(map(fmpz, terms))]
    while len(levels[-1]) > 1:
        layer = levels[-1]
        nxt = [layer[i-1]*layer[i] for i in range(1, len(layer), 2)]
        if len(layer) % 2:
            nxt.append(layer[-1])
        levels.append(nxt)
    modulus = levels[-1][0]
    common = (pow(fmpz(2), p, modulus) - 1).gcd(modulus)
    live = {0: common} if common > 1 else {}
    for layer in reversed(levels[:-1]):
        children = {}
        for i, g in live.items():
            for j in range(2*i, min(2*i+2, len(layer))):
                hit = g.gcd(layer[j])
                if hit > 1:
                    children[j] = hit
        live = children
    return {terms[i] for i, hit in live.items() if hit == terms[i]}


def direct(p, terms):
    base = fmpz(2)
    return {j for j in terms if pow(base, p, fmpz(j)) == 1}


def compare():
    grouped = records()
    print("parents", len(grouped), "multiple", sum(len(qs) > 1 for qs in grouped.values()),
          "largest block of labels", max(map(len, grouped.values())))
    for width in (16, 128, 512):
        totals = {direct: 0.0, batched: 0.0}
        size = hits = 0
        for row, (p, known) in enumerate(grouped.items()):
            terms = windows(p, known, width)
            for method in ((direct, batched) if row % 2 else (batched, direct)):
                start = process_time()
                result = method(p, terms)
                totals[method] += process_time() - start
                assert result == known, (p, known, result)
            assert result == {j for j in terms if pow(2, p, j) == 1}
            size += len(terms)
            hits += len(result)
        print("width", width, "terms", size, "hits", hits, "CPU direct / batch",
              round(totals[direct], 4), round(totals[batched], 4),
              "speed ratio", round(totals[direct]/totals[batched], 4))


if __name__ == "__main__":
    small()
    compare()
