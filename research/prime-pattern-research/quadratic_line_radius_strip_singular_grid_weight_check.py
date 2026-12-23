"""Independent ten-bit wheel and correction using 16 conjugate cube ratios."""

from collections import Counter
from itertools import islice
from math import isqrt, prod

import numpy as np

from quadratic_line_radius_strip_singular_grid_ray_check import (
    Y, height, jacobi, lexicographic_basis_solution, multiply, norm, primes,
)


def trial_primes():
    flags = np.ones(2**17, dtype=bool)
    flags[:2] = False
    for p in range(2, isqrt(len(flags))+1):
        if flags[p]:
            flags[p*p::p] = False
    return np.flatnonzero(flags).astype(np.uint64)


def stream(u0, v0, divisors):
    u = 4096+u0
    while True:
        for v in range(v0-1024, v0+1024, 32):
            q = ((4*u+v)**2+31*v*v)//8
            if q <= Y or q % 3 == 0 or pow(2, q-1, q) != 1:
                continue
            # A passing Fermat screen still needs exact trial division.
            root = isqrt(q)
            assert root < 2**17
            end = divisors.searchsorted(root, side="right")
            if np.any(q % divisors[:end] == 0):
                continue
            lam = (2*u+v, -v)
            cube = multiply(multiply(lam, lam), lam)
            x, y = multiply(cube, (0, 1))
            assert x % 8 == y % 8 == 0
            beta = x//8, y//8
            assert norm(beta) == q**3
            yield q, beta
        u += 32


def choose(wheel, mandatory, free):
    # Fix the first two unknowns to one for the special prime and neutral product.
    size = len(free)+2
    rhs = 1 << size
    rows = [rhs | 1, rhs | 2]
    special = mandatory[0][0]
    neutral = prod(q for q, _ in mandatory[1:])
    values = np.array([q for q, _ in free], dtype=np.uint64)
    for p in wheel:
        vector = int(jacobi(special, p) < 0) | (int(jacobi(neutral, p) < 0) << 1)
        base = (values % p).astype(np.uint32)
        powers = base.copy()
        for digit in bin((p-1)//2)[3:]:
            powers = powers*powers % p
            if digit == "1":
                powers = powers*base % p
        assert np.all((powers == 1) | (powers == p-1))
        vector |= int.from_bytes(np.packbits(powers != 1, bitorder="little"), "little") << 2
        if p != 3 and p % 8 in (1, 7):
            vector |= rhs
        rows.append(vector)
    solution, used = lexicographic_basis_solution(rows, size)
    assert used-2 == 1901
    return mandatory+[pair for i, pair in enumerate(free, 2) if solution >> i & 1]


def correction(chosen, b):
    # For each ideal cube take the ratio of conjugate to original odd component.
    r, = [a for a in range(1, 512, 2) if (a*a-a+8) % 512 == 0]
    roots = {a**3 % 512: a for a in range(1, 512, 2)}
    assert len(roots) == 256
    initial = r
    shifts = Counter()
    for i, (q, (x, y)) in enumerate(chosen):
        plus = (x+y*r) % 512
        minus = (x+y*(1-r)) % 512
        assert plus*minus % 512 == pow(q, 3, 512)
        assert roots[plus] % 32 == roots[minus] % 32 == (7 if not i else 31)
        ratio = minus*pow(plus, -1, 512) % 512
        assert ratio % 32 == 1
        shifts[ratio//32] += 1
        initial = initial*plus % 512

    # (1+32h)(1+32k) = 1+32(h+k) mod 512. Batch identical
    # choices by Frobenius in the binary group algebra of C3 x C16.
    states = {(0, 0)}
    for step, count in shifts.items():
        while count:
            power = count & -count
            states ^= {((k+power) % 3, (z+power*step) % 16) for k, z in states}
            count -= power
    odd = set()
    for k, z in states:
        if (1+len(chosen)+k) % 3:
            continue
        unit = roots[initial*(1+32*z) % 512]
        trace = (unit+2*b*pow(unit, -1, 512)) % 512
        odd ^= {(8*b-trace*trace) % 1024}
    assert len(odd) % 2 and all(label % 64 == 63 for label in odd)
    print("ratio frequencies", [shifts[i] for i in range(16)])
    print("unscaled odd labels", sorted(odd))
    return odd


def check():
    divisors = trial_primes()
    wheel = [p for p in primes() if p not in (2, 31)]
    source = stream(3, -7, divisors)
    mandatory = [next(stream(11, 17, divisors))]
    mandatory.extend(islice((pair for pair in source if pair[0] % 3 == 2), 3048))
    assert len(mandatory) == 3049 and all(q % 24 == 17 for q, _ in mandatory[1:])
    free = list(islice(source, 1901))
    assert len(set(q for q, _ in mandatory+free)) == len(mandatory)+len(free)
    chosen = choose(wheel, mandatory, free)
    b = prod(q for q, _ in chosen)
    inert = sum(q % 3 == 2 for q, _ in chosen)
    negatives = sum(jacobi(8*b, p) == -1 for p in wheel if p != 3)
    assert b % 3 == 1 and b % 32 == 17 and jacobi(8*b, 31) == 1
    assert negatives == 1897 and (len(chosen), inert) == (3993, 3516)
    assert (b.bit_length(), b % 10**12) == (116622, 404283850801)
    print("mandatory, free, selected, inert, bits, residue, negatives",
          len(mandatory), len(free), len(chosen), inert, b.bit_length(), b % 10**12, negatives)
    initial, low, high = height(b.bit_length())
    raw = correction(chosen, b)
    orbit = []
    for j in range(initial, initial+16):
        scale = pow(31, 2*j, 1024)
        labels = {scale*x % 1024 for x in raw}
        if 1023 in labels:
            orbit.append((j, sorted(labels)))
    assert len(orbit) == len(raw)
    assert orbit[0] == (33514638, [63, 383, 575, 703, 831, 895, 1023])
    print("initial height, log2(A/X) bounds", initial, low, high)
    print("passing heights", [j for j, _ in orbit])
    print("first passing height and odd labels", orbit[0])


if __name__ == "__main__":
    check()
