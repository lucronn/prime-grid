"""Exact norm and inertness checks for the 56 archived Mersenne parents."""

import csv
import json
from itertools import product
from math import gcd, isqrt, prod
from pathlib import Path

from flint import fmpz


HERE = Path(__file__).resolve().parent
ARCHIVE = HERE.parent.parent
FIELDS = (1, 2, 3, 7, 11, 19, 43, 67, 163)
EXTRA = {332221009: 31, 332250749: 31, 332333819: 23, 500000009: 107, 503807377: 467}


def require(condition, detail):
    if not condition:
        raise ValueError(detail)


def archive_factors():
    factors = {}
    for folder in (ARCHIVE, HERE.parent):
        for path in folder.glob("M[0-9]*.csv"):
            p = int(path.stem[1:])
            for row in csv.DictReader(path.read_text().splitlines()):
                require(int(row["Exponent"]) == p, path)
                factors.setdefault(p, set()).add(int(row["Factor"]))
    require(len(factors) == 56 and sum(map(len, factors.values())) == 63, "factor coverage")
    return factors


def class_number(d):
    """Count reduced positive binary forms of fundamental discriminant -d."""
    require(d % 4 == 3 and fmpz(d).is_prime(), d)
    count = 0
    for a in range(1, isqrt(d // 3) + 1):
        for b in range(-a, a+1):
            c, rem = divmod(b*b + d, 4*a)
            if rem or c < a or (b < 0 and (abs(b) == a or a == c)):
                continue
            count += 1
    return count


def norm_witness(d, factors):
    """Combine all signs by CRT and run Cornacchia on the product f or 4f."""
    f = prod(factors)
    roots = []
    for q in sorted(factors):
        root = int(fmpz(-d).sqrtmod(q))
        term = root * (f // q) * pow(f // q, -1, q)
        roots.append((term, -term))
    for terms in product(*roots):
        residue = sum(terms) % f
        for scale in (1, 4):
            if scale == 4 and d % 4 != 3:
                continue
            n = scale * f
            for lift in range(scale):
                x, y = n, residue + lift * f
                if (y*y + d) % n:
                    continue
                while y*y > n:
                    x, y = y, x % y
                b = isqrt((n - y*y) // d)
                if y*y + d*b*b == n:
                    a, b = (2*y, 2*b) if scale == 1 else (y, b)
                    require(a*a + d*b*b == 4*f, (d, a, b))
                    require(a % 2 == b % 2 and (d % 4 == 3 or a % 2 == 0), (d, a, b))
                    return [a, b]
    raise ValueError(f"Missing norm witness for {f} in field d={d}")


def analyze(p, factors):
    require(fmpz(p).is_prime(), p)
    for q in factors:
        require(fmpz(q).is_prime() and (q-1) % (2*p) == 0 and pow(2, p, q) == 1, (p, q))
    f = prod(factors)
    residue, rem = divmod(pow(2, p, f*f) - 1, f)
    require(rem == 0 and gcd(residue, f) == 1, (p, f))
    witnesses = {}
    for d in FIELDS + ((EXTRA[p],) if p in EXTRA else ()):
        # The Jacobi symbol depends only on C mod 8d. All q exceed d.
        c = (pow(2, p, 8*d*f) - 1) // f
        symbol = int(fmpz(-d).jacobi(c))
        require(abs(symbol) == 1, (p, d, c))
        if symbol == -1 and all(pow(-d, (q-1)//2, q) == 1 for q in factors):
            witnesses[d] = norm_witness(d, factors)
    return dict(f=str(f), c_mod_24=(pow(2, p, 24*f) - 1) // f, witnesses=witnesses)


def summary(records):
    counts = {d: sum(d in r["witnesses"] for r in records.values()) for d in FIELDS}
    misses = sorted(p for p, r in records.items() if set(r["witnesses"]).isdisjoint(FIELDS))
    return dict(parents=len(records), covered=len(records)-len(misses), misses=misses,
                field_counts=counts, pairs=sum(counts.values()))


def main():
    factors = archive_factors()
    records = {p: analyze(p, factors[p]) for p in sorted(factors)}
    pending = {}
    for entry in json.loads((ARCHIVE / "ll_radicals.json").read_text())["remaining_ll"]:
        p = entry["p"]
        pending[p] = records[p]
        for key in ("f", "c_mod_24"):
            require(records[p][key] == entry[key], (p, key))
    require(len(pending) == 16, "pending LL coverage")
    archive = summary(records)
    ll = summary(pending)
    require(ll["misses"] == [332221009, 332250749, 332333819] and ll["pairs"] == 37, ll)
    require(archive["covered"] == 51 and archive["pairs"] == 125, archive)
    require(archive["misses"] == sorted(EXTRA), archive)
    for p, d in EXTRA.items():
        require(d in records[p]["witnesses"], (p, d))
    classes = {d: class_number(d) for d in sorted(set(EXTRA.values()))}
    require(classes == {23: 3, 31: 3, 107: 3, 467: 7}, classes)
    print(json.dumps(dict(class_one_ll=ll, class_one_archive=archive,
                          extra_class_numbers=classes, records=records), indent=2))


if __name__ == "__main__":
    main()
