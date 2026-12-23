"""Check coefficient-height and dyadic interpolation caps on shared root proposals."""

from collections import Counter
from itertools import combinations
from math import gcd, prod
from random import Random

from cubic_lift import cubic, determinant, fields, lift, matrix, pool, projector, roots, verify_projector
from dyadic import N_BITS
from eta import SUPPLY
from cubic_period import characters


def cap(n, degree, height, precision, width, coefficient_bits):
    d = 3*degree
    total = 3*(degree*n+height+degree.bit_length())+coefficient_bits
    retained = max(precision-width*d, 0)
    return max(d, (total-retained-1)//(n-1))


def evaluate(coeffs, k):
    result = 0
    for a in reversed(coeffs):
        result = result*k+a
    return result


def check(a, b, n, m, x, values, precision, counts):
    degree = max(len(a), len(b))-1
    height = max(abs(z).bit_length() for z in (*a, *b))
    width = 6
    bits = (1+3*m+m*abs(x)).bit_length()
    bound = cap(n, degree, height, precision, width, bits)
    w = 1 << n
    aa = sum(c*w**(degree-i) for i, c in enumerate(a))
    bb = sum(c*w**(degree-i) for i, c in enumerate(b))
    integer = cubic(aa, bb, m, x)
    hits = []
    for v, k in values:
        assert 1 <= k <= 2**width and v == k*w-1
        ak, bk = evaluate(a, k), evaluate(b, k)
        value = cubic(ak, bk, m, x)
        assert (integer-value*w**(3*degree)) % v == 0
        if gcd(bk, v) == 1 and value % (v << precision) == 0:
            hits.append(v)
    if integer == 0:
        assert aa == bb == 0 and not hits
        counts["vanishing"] += 1
    if len(hits) > 3*degree:
        assert integer % (prod(hits) << max(precision-width*3*degree, 0)) == 0
        counts["interpolation"] += 1
    assert len(hits) <= bound
    counts["checks"] += 1
    counts["hits"] += len(hits)
    return hits


def combine(residues):
    u, modulus = 0, 1
    for root, v in residues:
        u += modulus*((root-u)*pow(modulus, -1, v) % v)
        modulus *= v
    return u, modulus


def linear_controls(available, values, n, m, x, counts):
    even, w = lift(0, 2, n, m, x)
    for selected in combinations(available, 4):
        ks = [(v+1)//w for _, v in selected]
        shared_parity = len({k % 2 for k in ks}) == 1
        # The denominator k specializes to 1 after clearing W. A constant
        # denominator would contribute a spurious W to both arguments.
        slope = even+(w//2 if shared_parity else w)
        residues = [((even-slope)*ks[0], w)]
        residues.extend(((u-slope)*k, v) for (u, v), k in zip(selected, ks))
        intercept, _ = combine(residues)
        hits = check([intercept, slope], [0, 1], n, m, x, values, n, counts)
        assert all(v in hits for _, v in selected)
        denominators = [abs(prod(i-j for j in ks if j != i)) for i in ks]
        loss = max((d & -d).bit_length()-1 for d in denominators)
        integer = cubic(w*intercept+slope, 1, m, x)
        assert integer % (1 << max(0, n-loss)) == 0
        assert (integer % w != 0) == shared_parity
        counts["linear", shared_parity] += 1


def repeated_controls(counts):
    # No regular repeated-factor positive exists in the original grid.
    # Use the integral U equation only, since x vanishes modulo five here.
    v = (52 << 7)-1
    assert v == 5*11**3
    (a, b), labels = characters((337,), False)
    assert labels[5] == labels[11] == 0 and gcd(v, b) == 1
    for u in roots(v, 337, 2*a-b):
        assert check([u], [1], 7, 337, 2*a-b, [(v, 52)], 0, counts) == [v]
        counts["repeated"] += 1
    assert counts["repeated"] == 9


def synthetic():
    counts = Counter()
    rng = Random(20261216)
    cases = pool()
    for n in (7, 9, 11):
        values = [(v, k) for v, (j, k) in cases.items() if j == n]
        for v, k in values:
            assert all(gcd(v, other) == 1 for other, _ in values if v != other)
        for m, x, y, labels in fields():
            available = []
            for v, k in values:
                us = roots(v, m, x)
                if us:
                    available.append((us[0], v))
            if not labels[2]:
                linear_controls(available, values, n, m, x, counts)
            for size in (1, 2, 3):
                for selected in combinations(available, size):
                    for precision in (0, n):
                        conditions = list(selected)
                        if precision:
                            if labels[2]:
                                continue
                            conditions.append(lift(0, 2, n, m, x))
                        u, modulus = combine(conditions)
                        hits = check([u], [1], n, m, x, values, precision, counts)
                        assert all(v in hits for _, v in selected)
                        e = projector(u, modulus, m)
                        assert all(verify_projector(e, v, m, x) for _, v in conditions)
                        det = determinant(matrix(e, m, x))
                        assert det and det % modulus**2 == 0
                        counts["planted", size, bool(precision)] += 1
            for degree in range(5):
                for _ in range(16):
                    a, b = [[rng.randint(-1024, 1024) for _ in range(degree+1)]
                            for _ in range(2)]
                    for precision in (0, n):
                        check(a, b, n, m, x, values, precision, counts)
                check(a, [0], n, m, x, values, 0, counts)
            check([-1, 1 << n], [-3, 3 << n], n, m, x, values, 0, counts)
    repeated_controls(counts)
    print("synthetic", dict(counts))


def target():
    n = N_BITS
    assert 2**200 > (2**192-1)*163
    assert 1+3*2**200+2**200*2**101 < 2**302
    for degree in (0, 1, 8, 64):
        for h in (n, 2*n):
            retained = cap(n, degree, h, h, 28, 302)
            unrestricted = cap(n, degree, h, 0, 28, 302)
            signed_bank = 37*3*2*retained
            print("degree, width/n, unrestricted, retained, 37 pairs, signed bank, fraction",
                  degree, h//n, unrestricted, retained, 37*retained, signed_bank, signed_bank/SUPPLY)
    assert n+3*203 < 2*(n-1)
    print("strict precision lower bounds for balanced or projector possibility", 2*n-606, 2*n-611)


if __name__ == "__main__":
    synthetic()
    target()
