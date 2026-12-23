"""Integer margins, signed convolution and small exact tripling carry gaps."""

from collections import Counter
from fractions import Fraction
from math import factorial, gcd

import numpy as np

from gfn_carry_period import phase


def exp_lower(q):
    return sum(q**i / factorial(i) for i in range(12))


def margins():
    length, base = 1 << 23, 1 << 39
    target = Fraction(43, 200)
    transfer = Fraction(1, 1 << 60)
    rounding = Fraction(4*length, base) + transfer
    required = 2*(target+transfer)
    first = (1-1/exp_lower(Fraction(2)))/2
    second = (1-1/exp_lower(Fraction(7, 3)))/2
    assert second > Fraction(4, 9) > first
    large_s = first - rounding - Fraction(6, base-1)
    large_norm = Fraction(4, 9) - rounding - Fraction(3*(base+1), 212*(base-1))
    assert min(large_s, large_norm) > required
    cost = Fraction(4*106*length, base) + transfer
    residual = 1 / exp_lower(Fraction(length, 8*105**3))
    assert residual < Fraction(405, 1000)
    many = Fraction(3, 8)*(1-residual) - cost
    one = (1-Fraction(5, 9)**2)/2 - cost
    assert min(one, many) > target+transfer
    print("Margins after transfer", [float(v-transfer) for v in
                                    (large_s/2, large_norm/2, many, one)])
    for axes in (1, 9, 10):
        count = 1
        while axes*(1-target)**count > Fraction(1, 1 << 64):
            count += 1
        print("Independent probes for", axes, "shifts", count,
              "expected until one difference <", float(1/target))


def centered(value, modulus):
    return (value+modulus//2) % modulus - modulus//2


def shifts(base, length, u, n):
    y = [centered(u*base**i, n) for i in range(length+1)]
    assert y[-1] == -y[0]
    digits = [(base*a-b)//n for a, b in zip(y, y[1:])]
    assert sum(a*base**i for i, a in enumerate(reversed(digits))) == y[0]
    return y[:-1], digits[::-1]


def changed_counts(mask, n):
    points = np.arange(n, dtype=np.int32)
    buf = np.frombuffer(mask, dtype=np.uint8)
    for start in range(1, n, 32):
        samples = points[start:start+32]
        translated = buf[(samples[:, None]*points) % n]
        yield from (translated ^ buf).sum(axis=1).tolist()


def check_shifts(base, length, counts):
    mask = phase(base, length)
    n = len(mask)
    rotations = {pow(base, j, n) for j in range(2*length)}
    packed = int.from_bytes(mask, "little")
    doubled = (packed << (8*n)) | packed
    keep = (1 << (8*n))-1

    def distance(v):
        shifted = (doubled >> (8*(v % n))) & keep
        return (shifted ^ packed).bit_count()

    low = (Fraction(1), None)
    for u, changed in enumerate(changed_counts(mask, n), 1):
        if u in rotations or gcd(u, n) != 1:
            continue
        y, digits = shifts(base, length, u, n)
        counts["units"] += 1
        counts["at most .2"] += 5*changed <= n
        counts["at most .215"] += 200*changed <= 43*n
        low = min(low, (Fraction(changed, n), (base, length, u)))
        assert abs(distance(u)-distance(1)) <= 2*changed
        if 4*max(map(abs, y)) >= n:
            counts["large coordinate"] += 1
            continue
        numerator = 2*sum(map(abs, y))
        norm = sum(map(abs, digits))
        assert 2*norm*n <= (base+1)*numerator
        if 3*numerator >= n:
            k = 3
            counts["fixed multiplier"] += 1
            assert k*numerator >= n
        else:
            k = (7*n+6*numerator-1)//(6*numerator)
            counts["variable multiplier"] += 1
            assert 7*n <= 6*k*numerator < 9*n
        assert abs(distance(k*u)-distance(k)) <= 2*changed
        assert distance(k)*(base-1) <= 2*k*n
        scaled = [k*abs(z) for z in y]
        assert 4*max(scaled) < 3*n
        if 4*max(scaled) >= n:
            assert any(4*abs(centered(a, n)) >= n for a in scaled)
        else:
            assert sum(2*abs(centered(a, n)) for a in scaled) == k*numerator
    return low


def convolution_controls():
    checks = 0
    for base, length in ((20, 4), (34, 8), (80, 16), (100, 32)):
        n = base**length+1
        for digits in ((-3,), (1, -1), (1, 2, -1), (-2, 1, 3, -2)):
            u = sum(a*base**i for i, a in enumerate(digits)) % n
            assert shifts(base, length, u, n)[1] == list(digits)+[0]*(length-len(digits))
            for x in (1, 7, n//3, n//2, n-1):
                z = [x*base**i % n for i in range(length)]
                signed = z + [-v for v in z]
                for i in range(length):
                    rotated = sum(a*signed[i+j] for j, a in enumerate(digits))
                    assert rotated % n == u*z[i] % n
                    checks += 1
            support = [i for i, a in enumerate(digits) if a]
            outputs = set()
            centers = []
            for i in range(length):
                touched = {(i-j) % length for j in support}
                if not touched.intersection(outputs):
                    outputs.update(touched)
                    centers.append(i)
            assert len(centers)*len(support)**2 >= length
    print("Signed convolution coordinates", checks)


if __name__ == "__main__":
    margins()
    convolution_controls()
    tally = Counter()
    smallest = min(check_shifts(base, length, tally)
                   for length, limit in ((2, 64), (4, 8))
                   for base in range(2, limit+1, 2) if base % 3)
    print("Small panel", tally, "minimum", smallest)
