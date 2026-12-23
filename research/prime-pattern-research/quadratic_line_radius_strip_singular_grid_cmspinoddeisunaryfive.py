"""Diagonal forms for every adaptive branch and a one-sided ternary reader."""

from collections import Counter
from math import gcd, isqrt, prod

from quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryjoint import SMALL, extra_bits
from quadratic_line_radius_strip_singular_grid_cmspintail import factors
from structure import primes_through

LIMIT = 1 << 18
# Discriminant, left and right square weights, multiplier, reduced form.
FORMS = (
    (-3, 4, 3, 1, (1, 1, 1)),
    (-15, 1, 15, 1, (1, 1, 4)),
    (-20, 1, 5, 2, (2, 2, 3)),
    (-7, 1, 7, 1, (1, 1, 2)),
    (-84, 3, 7, 1, (3, 0, 7)),
    (-11, 1, 11, 4, (1, 1, 3)),
    (-132, 3, 11, 2, (6, 6, 7)),
    (-312, 1, 78, 1, (1, 0, 78)),
    (-52, 1, 13, 2, (2, 2, 7)),
)


def reduced(d):
    for a in range(1, isqrt(abs(d)//3)+1):
        for b in range(-a, a+1):
            c, remainder = divmod(b*b-d, 4*a)
            if remainder or a > c or gcd(a, b, c) > 1:
                continue
            if b < 0 and (a == abs(b) or a == c):
                continue
            yield a, b, c


def classes():
    total = 0
    for d, _, _, _, wanted in FORMS:
        forms = list(reduced(d))
        good = []
        for a, b, c in forms:
            if any((a*x*x+b*x*y+c*y*y) % 24 == 7 for x in range(24) for y in range(24)):
                good.append((a, b, c))
        assert good == [wanted]
        total += len(forms)
        print("D, allowed, other classes", d, wanted, [f for f in forms if f != wanted])
    print("Classes", total)


def pairs(a, b, multiplier, limit=LIMIT):
    table = bytearray(limit)
    stop = limit*multiplier
    for u in range(1, isqrt((stop-1)//a)+1):
        value = a*u*u
        for v in range(1, isqrt((stop-1-value)//b)+1):
            n, r = divmod(value+b*v*v, multiplier)
            if not r:
                table[n] += 1
    return table


def ideal(powers, d):
    total = 1
    for p, e in powers:
        symbol = pow(d, (p-1)//2, p)
        assert symbol in (1, p-1)
        total *= e+1 if symbol == 1 else 1-e % 2
    return total


def check():
    tables = [pairs(a, b, h) for _, a, b, h, _ in FORMS]
    missing = {d: pairs(a, b, 1) for d, a, b, h, _ in FORMS if h != 1}
    principal39 = pairs(1, 39, 1)
    primes = set(primes_through(LIMIT))
    stats = Counter()
    controls = Counter()
    branches = Counter()
    examples = {}
    for n in range(7, LIMIT, 24):
        if gcd(n, SMALL) != 1:
            continue
        powers = factors(n)
        mask = extra_bits(n)
        stats["labels"] += 1
        for (d, _, _, _, _), table in zip(FORMS, tables):
            assert 2*table[n] == ideal(powers, d), (d, n)
            if d in missing:
                controls[d] += missing[d][n] != table[n]
        chosen = [0]+[1+2*i+((mask >> i) & 1) for i in range(4)]
        counts = [tables[i][n] for i in chosen]
        if not ideal(powers, 8):
            continue
        stats["physical labels"] += 1
        stats["repeated factors"] += any(e > 1 for _, e in powers)
        for i in range(4):
            other = 3+4*i-chosen[i+1]
            assert tables[other][n] == 0
        if not mask & 8:
            old = ideal(powers, -39)
            assert bool(old) == bool(counts[4])
            stats["changed by twist"] += old != 2*counts[4]
            if n in primes and not principal39[n]:
                controls[-39] += 1
                examples.setdefault("wrong class", n)
        bit = prod(counts)**2 % 3
        parity = prod(e+1 for _, e in powers)//2 % 2
        assert bit in (0, 1) and bit <= int(all(counts))
        if n in primes:
            assert counts == [1]*5 and bit
            branches[mask] += 1
        stats["joint"] += all(counts)
        stats["ternary"] += bit
        stats["parity"] += parity
        stats["composite passes"] += bit and n not in primes
        if bit != parity:
            examples.setdefault(("ternary vs parity", bit), (n, counts))
        if all(counts) and not bit:
            examples.setdefault("zero on support", (n, counts))
    assert len(branches) == 16 and len(controls) == 5 and min(controls.values()) > 0
    assert len(examples) == 4 and stats["repeated factors"] and stats["changed by twist"]
    print("Labels", dict(stats), "primes", sum(branches.values()), "min branch", min(branches.values()))
    print("Omitted multiplier or wrong class", dict(controls))
    print("Examples", examples)


if __name__ == "__main__":
    classes()
    check()
