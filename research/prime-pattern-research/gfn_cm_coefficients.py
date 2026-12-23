"""All moving monomial coefficients at small primes and three transfer controls."""

from collections import Counter
from fractions import Fraction
from math import gcd

import numpy as np

from gfn_cm_moving import negative_iterate, odd_exponent
from gfn_cm_trace import fields, shifts, squares


def literal(p, domain, table):
    result = {}
    for a in range(1, p):
        signs = {2*table[(value-a) % p]-1 for value in domain if value != a}
        if len(signs) == 1:
            result[a] = signs.pop()
    return result


def classify(m, e, power):
    kernel = gcd(e, m*m)
    if kernel == 1:
        return "odd_unit" if negative_iterate(m, e, power) else "odd_partial"
    if kernel == 2:
        return "even_unit" if negative_iterate(m, e//2, power) else "even_partial"
    if 64*kernel > m:
        return "large_kernel"
    return "odd_translate" if e % 2 else "even_translate"


def census(m):
    p, radius = m*m+1, (m & -m)//2
    table, mask = squares(p)
    square = np.asarray(table)
    power = odd_exponent(m)
    tally = Counter(fields=1)
    for eta in (1, -1):
        selected = ((square[2:-1] == 0) & (square[1:-2] == (eta == 1))
                    & (square[3:] == (eta == -1)))
        xs = (np.flatnonzero(selected)+2).tolist()
        assert len(xs) == m*m//8
        for k in range(-radius, radius+1):
            if not k:
                continue
            e = m+k
            group = classify(m, e, power)
            values = (pow(x, e, p) for x in xs)
            hits = shifts(p, mask, values, True, nonzero_only=True)
            if hits or m <= 20:
                domain = {pow(x, e, p) for x in xs}
                for a, sign in hits.items():
                    assert {pow(v-a, (p-1)//2, p) for v in domain if v != a} == {sign % p}
                if m <= 20:
                    assert literal(p, domain, table) == hits
            assert 1 not in hits
            if m >= 1024:
                if group.endswith("partial"):
                    assert set(hits) <= {1, p-1}
                elif group != "large_kernel":
                    assert not hits
            tally[group] += 1
            tally["coefficients"] += p-1
            if hits:
                tally["constants"] += len(hits)
                print("Constant", m, eta, e, hits)
        for e, sign in ((1, eta), (2, -1)):
            assert all(2*table[(pow(x, e, p)-1) % p]-1 == sign for x in xs)
            tally["controls"] += 1
    return tally


def wrong_sign_bounds(m, kernel_cap):
    # Each error divided by n decreases as M grows at fixed cap/M.
    root_bound = m+1
    n = m*m//2
    e2, e4, e6 = root_bound+3, 2*root_bound+5, 3*root_bound+7
    image = kernel_cap*(root_bound+1)
    return [
        Fraction(1, 16)-Fraction(e4+2*e2+4, n),
        Fraction(1, 4)-Fraction(2*root_bound+7, n),
        Fraction(5, 48)-Fraction(2*(6*e4+2*e6+image), 3*n),
        Fraction(1, 4)-Fraction(7*root_bound+1+4*image, 8*n),
    ]


def run():
    assert min(wrong_sign_bounds(1024, 16)) > 0
    floors = [624, 2499, 1040, 2499]
    bounds = wrong_sign_bounds(1 << 20, 1)
    assert all(a*10000 > b for a, b in zip(bounds, floors, strict=True))
    print("Conditional minority floors at M=2^20", [float(x) for x in bounds])
    small = Counter()
    for m in fields(256):
        small.update(census(m))
    print("Small fields", dict(small))
    for m in [1036, 1060, 1080]:
        assert m in fields(m)
        print("Transfer", m, dict(census(m)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable coefficient and branch controls")
    run()
