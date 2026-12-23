"""Exact rank of signed masks in the minimum digit band and near-miss controls."""

from decimal import Decimal, getcontext
from fractions import Fraction as F
from math import factorial, gcd

getcontext().prec = 60


def radius():
    power = 99_999_999*Decimal(10).ln()-332_192_804*Decimal(2).ln()
    r = (8-power.exp()).sqrt()
    assert Decimal("1.87342") < r < Decimal("1.87343") < Decimal(15)/8
    print("Radius and diameter in steps", r, 8*r/3)
    return r


def deficiency(keys):
    # Transpose of the two sets of parity checks. Every column has two ones.
    basis = {}
    for sign_cell, color_cell in keys:
        vector = {(0, sign_cell), (1, color_cell)}
        while vector:
            pivot = max(vector)
            if pivot not in basis:
                basis[pivot] = vector
                break
            vector ^= basis[pivot]
    return len(keys)-len(basis)


def abstract():
    for n in range(1, 7):
        full = [(t % 2, t % 3) for t in range(n)]
        loose = deficiency(full)
        failures = []
        for origin in range(7):
            kept = [pair for t, pair in enumerate(full) if (origin-t)**2 % 7 != 1]
            failures.append(deficiency(kept))
        assert any(failures) == (n == 6)
        assert (loose > 0) == (n >= 5)
        print("Length, no screen, through-seven deficiencies", n, loose, failures)


def direct(k, r):
    limit = int(r*(1 << k))
    center = 1 << (2*k+3)
    allowed = [x for x in range(1, limit+1) if gcd(x, 6) == 1]
    screened = [x for x in allowed if (center-x*x) % 7]
    ranks = []
    for a, b, pool in ((k, k-1, allowed), (k, k-1, screened),
                       (k-1, k-1, screened), (k, k-2, screened)):
        keys = [((x*x % (1 << a), x % 12 in (1, 11)),
                 (x*x % (1 << b), (x if x % 4 == 1 else -x) % 36)) for x in pool]
        ranks.append(deficiency(keys))
    assert ranks[1] == 0 and min(ranks[0], ranks[2], ranks[3]) > 0
    print("k, all, through seven, deficiencies", k, len(allowed), len(screened), ranks)


def supply():
    forbidden = {v for v in range(7) for j in (-4, -1, 0, 3)
                 if (v+3*j)**2 % 7 == 1}
    assert forbidden == {1, 2, 4, 6}
    # Charge at most eight roots above seven. For the pair, four suffice.
    mass = 4*(F(277, 100)-F(2, 7))
    tail = sum(F(4, i) for i in range(9, 17))
    assert mass+tail < 13
    # Use e < 11/4 to lower bound exp(-13).
    low = F(3, 7)*F(4, 11)**13-mass**42/factorial(42)
    rounding = 7*sum(1 << (48*j) for j in range(42))
    assert rounding < 1 << 1972
    for m in (2039, 2040):
        bound = ((1 << m)-1)*low-rounding
        assert bound > 1 << 2000
        print("Index bits, lower rate, supply exponent", m, float(low),
              (bound.numerator//bound.denominator).bit_length()-1)


def switches(k):
    scale = 1 << k
    center = 8*scale**2
    counts = []
    for lower, upper, step, shifts, a, b in (
            (7*scale//16, scale//2, 9*scale//4, (-1, 0), k-1, k-1),
            (0, scale//16, 3*scale//8, (-4, -1, 0, 3), k, k-2)):
        full = hits = 0
        for w in range(lower+1, upper, 4):
            if w % 3 == 0:
                continue
            values = [w+t*step for t in shifts]
            assert all(8*abs(x) < 15*scale and x % 4 == 1 for x in values)
            assert all(16*abs(x) <= 29*scale for x in values)
            assert sum(0 < x < scale//2 for x in values) == 1
            assert deficiency([((x*x % (1 << a), x % 3),
                                (x*x % (1 << b), x % 9)) for x in values]) == 1
            full += 1
            hits += all((center-x*x) % 7 for x in values)
        assert hits
        counts.append((full, hits))
    print("Switch controls, pair and four", k, counts)


if __name__ == "__main__":
    r = radius()
    abstract()
    for k in (9, 10, 11, 12):
        direct(k, r)
        switches(k)
    supply()
    print("Seconds per position", [days*86400/(1 << 22) for days in (193.92, 201.61)])
