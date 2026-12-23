"""Finite elliptic descent check for binomial squares in the sextic window."""

from fractions import Fraction
from math import gcd, isqrt
from time import process_time


P = (-2, 4)
T = (6, 36)
BRANCHES = [(b, sign) for b in range(4) for sign in (-1, 1)]


def add(left, right, prime=None):
    """Group addition on y^2 = x(x^2+24x+36). None is the point at infinity."""
    if left is None:
        return right
    if right is None:
        return left
    x, y = left
    a, b = right
    if x == a:
        if y != b or y == 0:
            return None
        num, den = 3*x*x+48*x+36, 2*y
    else:
        num, den = y-b, x-a
    if prime is None:
        slope = Fraction(num, den)
    else:
        slope = num*pow(den, -1, prime) % prime
    u = slope*slope-24-x-a
    v = slope*(x-u)-y
    if prime is None:
        return u, v
    return u % prime, v % prime


def small_table():
    """Compare every rational point of naive x-height <= 256 with aP+bT."""
    found = {None}
    for v in range(1, 17):
        for u in range(-256, 257):
            if gcd(u, v) != 1:
                continue
            square = u*(u*u+24*u*v*v+36*v**4)
            if square < 0 or isqrt(square)**2 != square:
                continue
            for sign in (1, -1):
                found.add((Fraction(u, v*v), Fraction(sign*isqrt(square), v**3)))
    assert add(T, T) == (0, 0)
    assert add(P, (6, -36)) == (-3, -9)
    table = {}
    for a in range(-2, 3):
        point = None
        for _ in range(abs(a)):
            point = add(point, P if a > 0 else (-2, -4))
        for b in range(4):
            table[a, b] = point
            point = add(point, T)
    assert len(found) == 20 and found == set(table.values())
    return table


def orbit(point, p):
    """All multiples in one period of the reduced point."""
    point = point[0] % p, point[1] % p
    points = [None]
    cur = point
    while cur is not None:
        assert len(points) <= 2*p+1
        points.append(cur)
        cur = add(cur, point, p)
    return points


def survives(point, sign, p):
    # A failed inversion leaves the branch open at this prime.
    if point is None:
        return True
    x, v = point
    u = (x+3) % p
    if not u:
        return True
    t = (v+5*u+9)*pow(2*u, -1, p) % p
    if t == 4:
        return True
    a = 12-3*t
    b = 4*t**3-24*t*t+30*t-28
    disc_root = 2*(t-1)*(u-2*t*t+10*t-5)
    # (N - t^2)/58 for this sign of the quadratic formula.
    delta = (-b+sign*disc_root-2*a*t*t)*pow(116*a, -1, p) % p
    return pow(delta, (p-1)//2, p) != p-1


def sieve(limit):
    size = 2*limit+1
    masks = {branch: (1 << size)-1 for branch in BRANCHES}
    counts = []
    for p in range(31, 294):
        if any(p % d == 0 for d in range(2, isqrt(p)+1)):
            continue
        multiples = orbit(P, p)
        torsion = orbit(T, p)
        assert len(torsion) == 4
        period = len(multiples)
        repetitions = (size+period-1)//period
        # Copy each disjoint period of bits by multiplying by a geometric sum.
        repeat = ((1 << (period*repetitions))-1)//((1 << period)-1)
        for b, sign in BRANCHES:
            period_bits = 0
            for i, base in enumerate(multiples):
                if survives(add(base, torsion[b], p), sign, p):
                    period_bits |= 1 << ((i+limit) % period)
            masks[b, sign] &= period_bits*repeat
        counts.append((p, sum(v.bit_count() for v in masks.values())))
    slots = set()
    for (b, sign), mask in masks.items():
        while mask:
            bit = mask & -mask
            slots.add((bit.bit_length()-1-limit, b, sign))
            mask -= bit
    return slots, counts


def check_residual(table, slots):
    exceptional = []
    for a, b, sign in sorted(slots):
        assert abs(a) <= 2
        point = table[a, b]
        if point is None:
            exceptional.append("infinity")
            continue
        x, v = point
        u = x+3
        if u == 0:
            t = Fraction(19, 4)
        else:
            t = Fraction(v+5*u+9, 2*u)
        y = Fraction(u-2*t*t+10*t-5, 2)
        assert y*y == t**4-10*t**3+30*t*t-34*t+49
        qa, qb, qc = 12-3*t, 4*t**3-24*t*t+30*t-28, 9*t
        if qa == 0:
            norm = -qc/qb
        else:
            norm = (-qb+sign*4*(t-1)*y)/(2*qa)
        assert qa*norm**2+qb*norm+qc == 0
        assert norm <= t*t
        exceptional.append((t, norm))
    return exceptional


def main():
    start = process_time()
    assert 928*402_656_251**2 < 1 << 68
    assert 55*20736 < 1 << 21
    table = small_table()
    print("Points of height through 256", len(table))
    rows = [(93, 5), (4125, 8), (1_000_000, 12)]
    largest = 3*(1 << rows[-1][1])-1
    slots, counts = sieve(largest)
    print("Prime and surviving branches",
          [(p, n) for p, n in counts if p in (31, 53, 83, 113, 151, 211, 293)])
    for bits, depth in rows:
        height_bits = 8*bits+160
        assert height_bits < 4**depth
        limit = 3*(1 << depth)-1
        kept = {row for row in slots if abs(row[0]) <= limit}
        residual = check_residual(table, kept)
        assert len(kept) == 18 and residual.count("infinity") == 2
        print("Coefficient bits, descents, index limit, branches, residuals",
              bits, depth, limit, 8*(2*limit+1), len(kept))
    pairs = {row for row in residual if row != "infinity"}
    print("Residual t,N", [(str(t), str(n)) for t, n in sorted(pairs)])
    print("CPU seconds", round(process_time()-start, 5))


if __name__ == "__main__":
    main()
