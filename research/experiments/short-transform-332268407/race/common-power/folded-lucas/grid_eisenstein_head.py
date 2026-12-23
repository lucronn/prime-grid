"""Decode a 64-byte leading window into a superset of at most seven hits."""
from fractions import Fraction
from itertools import combinations
from math import comb, gcd, isqrt, lcm, prod
from random import Random
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz
from gmpy2 import mpz, powmod

from grid_eisenstein_angles import parameters
from grid_eisenstein_monomial import B, four
from grid_eisenstein_wheel import M, build

MAX_HITS = 7
PREFIX_BITS = 480
CUTOFF = 1880
PRECISION = 832


def whole(value):
    """Extract a certified floor. Never choose a side of a precision boundary."""
    n = value.floor().unique_fmpz()
    if n is None:
        raise ArithmeticError("Increase interval precision")
    return int(n)


def length(value):
    return whole(value.log()/arb(2).log())+1


def pack(bits, head):
    if not 0 < bits < 1 << 32 or head.bit_length() != PREFIX_BITS:
        raise ValueError("Unrepresentable leading window")
    return bits.to_bytes(4, "big")+head.to_bytes(60, "big")


def planted(positions, scale):
    """Create a control window using intervals, without expanding the integer."""
    value = prod((1+scale*(a*a)/d for a, _, d in positions), start=arb(1))
    bits = length(value)
    return pack(bits, whole(value/arb((1, bits-PREFIX_BITS))))


def recover(word, scale):
    """Return the hit count and the exact highest coefficient in T."""
    if len(word) != 64 or not scale >= arb((1, 512)):
        raise ValueError("Need a 64-byte window and T at least 2^512")
    bits = int.from_bytes(word[:4], "big")
    head = int.from_bytes(word[4:], "big")
    if head.bit_length() != PREFIX_BITS:
        raise ValueError("Unnormalized leading window")
    if bits == 1 and head == 1 << (PREFIX_BITS-1):
        return 0, Fraction(1)

    size = length(scale)
    k = next((j for j in range(1, MAX_HITS+1)
              if j*(size-33) < bits <= j*(size+3)), None)
    if k is None:
        raise ValueError("Product length outside the one-to-seven-hit range")
    # Divide the dyadic head by T^k, scaled by 2^512 for integer rounding.
    ratio = arb((head, bits-PREFIX_BITS+512))/scale**k
    rounded = whole(ratio.mid())
    if not abs(ratio-rounded) < 2:
        raise ArithmeticError("Increase interval precision")
    approximation = Fraction(rounded, 1 << 512)
    coefficient = approximation.limit_denominator((1 << (32*k))-1)
    if coefficient <= 0 or abs(approximation-coefficient) >= Fraction(1, 1 << 460):
        raise ValueError("No leading coefficient within the error bound")
    return k, coefficient


def decode(word, scale, split):
    """Use the split primes defining the selected grid, in increasing order."""
    k, coefficient = recover(word, scale)
    if k == 0:
        return 0, []
    product_a = isqrt(coefficient.numerator)
    if product_a**2 != coefficient.numerator:
        raise ValueError("Invalid product of selected numerators")

    # Count multiplicities, but form pairs from the distinct prime support.
    remaining = coefficient.denominator
    support = []
    total = 0
    for p in split:
        if product_a % p == 0:
            raise ValueError("A numerator uses an excluded split prime")
        if remaining % p:
            continue
        support.append(p)
        while remaining % p == 0:
            remaining //= p
            total += 1
    if remaining != 1 or total != 2*k:
        raise ValueError("Invalid product of selected denominators")
    candidates = [position for r, s in combinations(support, 2)
                  for position in four(r, s) if product_a % position[0] == 0]
    if len(candidates) < k:
        raise ValueError("Too few possible coordinates")
    return k, sorted(candidates)


def measured_controls():
    """Compute actual prime-product gcds for ten reduced coordinates."""
    split = [7, 13, 19]
    small = lcm(*(i for i in range(1, 39) if gcd(i, 6) == 1))
    positions = [p for r, s in combinations(split, 2) for p in four(r, s)
                 if gcd(p[0], prod(split)) == 1]
    assert len(positions) == 10
    for w, expected in ((1, []), (19, [(17, 9, 133)]),
                        (311, [(25, 11, 247), (31, 3, 247)])):
        multiplier = small*small*w
        assert 3**144 > 64*multiplier**2
        z = 3**144*multiplier
        t = z*(z+1)
        labels = [1+t*a*a//d for a, _, d in positions]
        primes = [n for n in labels if fmpz(n).is_prime()]
        truth = sorted(p for p, n in zip(positions, labels) if n in primes)
        assert truth == expected
        modulus = mpz(prod(labels))
        x = powmod(2, mpz(small*small*t//3), modulus)
        g = int(gcd(modulus, x*x+x+1))
        assert g == prod(primes)
        bits = g.bit_length()
        word = pack(bits, (g << PREFIX_BITS) >> bits)
        assert planted(truth, arb(t)) == word
        count, candidates = decode(word, arb(t), split)
        assert count == len(truth) and set(truth) <= set(candidates)
        print("Reduced W, bits, true positions, shortlist", w, bits, truth, candidates)


def selected_grid():
    """Enumerate all four norm orientations using a divisibility bitmap."""
    a_lcm, primes, x, y, _ = parameters()
    keep = primes >= CUTOFF
    split = primes[keep].tolist()
    x, y = x[keep], y[keep]
    allowed = np.ones(2*B+1, dtype=bool)
    for p in split:
        allowed[::p] = False
    count = 0
    for i in range(len(split)-1):
        u, v = x[i+1:], y[i+1:]
        for sign in (1, -1):
            real = x[i]*u-3*sign*y[i]*v
            imag = x[i]*sign*v+y[i]*u
            count += np.count_nonzero(allowed[abs(real+3*imag)])
            count += np.count_nonzero(allowed[abs(real-3*imag)])
    assert len(split) == 3116 and count == 15_395_953
    print("Selected split primes, raw coordinates, retained", len(split),
          4*comb(len(split), 2), count)
    factor, _, _ = build()
    z = arb(3)**M*int(factor*a_lcm*a_lcm)
    scale = z*(z+1)
    print("T bits, upper bound on seven-hit bits", length(scale),
          MAX_HITS*(length(scale)+3))
    assert MAX_HITS*(length(scale)+3) < 1 << 32
    return scale, split, allowed


def planted_controls(scale, split, allowed):
    rng = Random(30_030)
    assert decode(planted([], scale), scale, split) == (0, [])
    print("Hits, trials, min, mean, max shortlist, exact recoveries")
    for k in range(1, MAX_HITS+1):
        sizes = []
        for _ in range(128):
            hits = []
            while len(hits) < k:
                position = rng.choice(four(*sorted(rng.sample(split, 2))))
                if allowed[position[0]] and position not in hits:
                    hits.append(position)
            word = planted(hits, scale)
            count, candidates = decode(word, scale, split)
            assert count == k and set(hits) <= set(candidates)
            assert len(candidates) <= 4*comb(2*k, 2)
            sizes.append(len(candidates))
        print(k, len(sizes), min(sizes), sum(sizes)/len(sizes), max(sizes),
              sizes.count(k))

    # A truthful eight-hit length is already beyond the recognized range.
    eight = [p for r, s in combinations(split[:5], 2)
             for p in four(r, s) if allowed[p[0]]][:8]
    assert len(eight) == 8
    try:
        decode(planted(eight, scale), scale, split)
    except ValueError as error:
        assert "length" in str(error)
    else:
        raise AssertionError("Accepted an eight-hit product")

    # Swapping the two a values preserves the product of the leading terms.
    left = [(2411, 2279, 5348611), (4049, 307, 4169287)]
    right = [(4049, 1291, 5348611), (2411, 1903, 4169287)]
    assert all(allowed[a] for a, _, _ in left+right)
    word = planted(left, scale)
    assert word == planted(right, scale)
    count, candidates = decode(word, scale, split)
    assert count == 2 and set(left+right) <= set(candidates)
    print("Two distinct two-hit sets with the same word", word.hex())
    print("Collision shortlist", candidates)


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions for the leading-window replay")
    ctx.threads = 1
    start = process_time()
    with ctx.workprec(PRECISION):
        measured_controls()
        planted_controls(*selected_grid())
    print("CPU seconds", process_time()-start)


if __name__ == "__main__":
    main()
