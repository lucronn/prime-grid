"""Independent, integer checks of shift-44 selection and aggregate occupancy."""

from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from math import comb, isqrt, prod

M = 6_664_809
SIDE = 2766
STEP = 1 << 23
LIMIT = 1 << 17
SCALE = 10**24


def odd(marked, cells):
    return (marked & cells).bit_count() & 1


def masks():
    # The eight bits are four cells in each of two rows.
    sharp = failing = checks = 0
    for marked in range(1 << 8):
        detected = 0
        for rows, cols in product(range(4), range(16)):
            first = 15 * (rows & 1) + 240 * (rows >> 1)
            second = 17 * cols & ~first
            third = 255 ^ first ^ second
            chosen = third
            if odd(marked, first):
                chosen = first
            elif odd(marked, second):
                chosen = second
            certified = odd(marked, chosen)
            detected += certified
            # Query only the low row, then successive low column bits.
            for low in (15, 85, 51):
                chosen &= low if odd(marked, chosen & low) else ~low
            if certified:
                assert chosen.bit_count() == 1 and chosen & marked
            elif marked and not (chosen & marked):
                failing += 1
            checks += 1
        if marked.bit_count() % 2:
            assert detected == 64
        elif marked:
            assert detected >= 16
            sharp += detected == 16
    assert sharp and failing
    print("Arms, sharp inputs, unverified failures", checks, sharp, failing)


def one_column():
    changed_any = changed_odd = checked = 0
    for k in (3, 4, 7, 8):
        strikes = []
        for x, y, z in product(range(k), repeat=3):
            values = (x, x+y, x+2*y, z, z+y+1, z+2*y+2)
            strikes.append(sum((v % k == 0) << i for i, v in enumerate(values)))
        for selected in range(64):
            size = selected.bit_count()
            miss = F(sum((s & selected) == selected for s in strikes), k**3)
            parity = F(sum(odd(s, selected) for s in strikes), k**3)
            a = abs(miss-F(1, k**size))
            b = abs(parity-(1-F(k-2, k)**size)/2)
            assert a*k*k <= (2 if size >= 2 else 0)
            assert b*k*k <= 4*comb(size, 2)
            changed_any += a > 0
            changed_odd += b > 0
            checked += 1
    assert changed_any and changed_odd
    print("Gate subsets, changed any and odd", checked, changed_any, changed_odd)


def upper_exp(x):
    # Even partial sum dominates exp(-x) for x >= 0.
    term = total = F(1)
    for i in range(1, 35):
        term *= -x/i
        total += term
    return total


def product_controls():
    lower = {}
    for n in range(25):
        x = F(n, 10)
        lower[n] = upper_exp(x)-x**35/prod(range(1, 36))
    checked = large = 0
    for nums in combinations_with_replacement(range(21), 4):
        if sum(nums) > 24:
            continue
        signed = F(prod(10-a for a in nums), 10**4)
        assert signed <= lower[sum(nums)]
        large += sum(a > 10 for a in nums) == 2
        checked += 1
    assert large and F(1, 4) > upper_exp(F(3))
    print("Product controls, two large marginals", checked, large)


def columns():
    # Eratosthenes on ordinary integers then mark k by prime divisibility.
    bound = isqrt(STEP*LIMIT-1)
    prime = bytearray([1])*(bound+1)
    for n in range(2, isqrt(bound)+1):
        if prime[n]:
            prime[n*n::n] = bytes(bound//n-n+1)
    valid = bytearray([1])*LIMIT
    for p in range(3, bound+1, 2):
        if prime[p]:
            first = pow(-STEP, -1, p)
            valid[first::p] = bytes((LIMIT-1-first)//p+1)

    def up(n):
        return (SCALE+n-1)//n

    ks = [k for k in range(512, LIMIT) if valid[k]]
    assert len(ks) == 9704
    u = F(sum(up((k-1)**2) for k in ks)+up(LIMIT-2), SCALE)
    before = [k for k in ks if k < 65536]
    assert len(before) == 5011
    square = F(sum(up(k*(STEP*k+1)) for k in before)+up(STEP*65535), SCALE)
    assert u < F(".000154190") and square < F("1.919270195e-11")
    print("U and square ceilings", float(u), float(square))
    return u


def half_sizes():
    # Reflection gives two tails for one axis, axes are independent.
    term = tail = 1
    for j in range(1, SIDE-2048):
        term = term*(SIDE-j+1)//j
        tail += term
    single = F(tail, 1 << (SIDE-1))
    risk = single*(2-single)
    assert risk < F("1e-130")
    full = (SIDE-1).bit_length()
    for a in range(SIDE-2048, 2049):
        assert 1+(a-1).bit_length()+full <= 24
        assert 2+(SIDE-a-1).bit_length()+11 <= 24
    print("Bad mask probability", float(risk))
    return risk


def cost():
    u = columns()
    risk = half_sizes()
    charge = F("1.2")**2*u/(1-u)
    debit = M*F("1.919270195e-11")+F(".0040042001")+risk
    print("Weighted any, parity and uniform any charge", *map(float, (charge, 2*charge, 2*u)))
    for density in (F(1), F(".99")):
        t = M*F("1.781072417990197")*32*density/333192839
        any_hit = 1-upper_exp(t)
        parity = (1-upper_exp(2*t))/2
        weighted = (any_hit-charge+3*(parity-2*charge))/4-debit
        uniform = weighted-(2*u-charge)/4
        assert weighted > uniform > F(".500087571661")
        print("Density, T, weighted floor, uniform floor",
              *map(float, (density, t, weighted, uniform)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    masks()
    one_column()
    product_controls()
    cost()
