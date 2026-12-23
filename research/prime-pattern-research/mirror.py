"""A uniform prime-density ceiling for every reflected XOR mask."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import exp, factorial, gcd
from time import process_time

import numpy as np

from digit_sieve import LO, M, SIEVE_BITS, TERMS, reciprocal_product_bound


PAIRS = M // 2 - 1


def paired_coefficients(m, signs):
    """The free bits specify the low half. The mask determines the rest."""
    base = (1 << (m-1)) + 1
    weights = []
    for i, s in enumerate(signs, 1):
        reflected = 1 << (m-1-i)
        if s == -1:
            base += reflected
        weights.append((1 << i) + s * reflected)
    return base, weights


def short_control():
    for u, v in product((1, -1), repeat=2):
        p, q = 4-u, 4-v
        vector = (-2*q*u, 4*q+p*v, -2*p)
        assert sum(a*a for a in vector) // gcd(p, q)**2 == (425 if u != v else 25 + 8*u)
    b = 2
    length = b+7
    m = 2 * (length + 2)
    fractions = [(a, q) for q in range(7, 32, 2)
                 for a in range(1, q) if gcd(a, q) == 1]
    words = [((2*a % q) << (length+7)) // q for a, q in fractions]
    assert len(words) == len(set(words))
    tested = 0
    minimum = 1.0
    for signs in product((1, -1), repeat=length+1):
        _, weights = paired_coefficients(m, signs)
        types = [x*y for x, y in zip(signs, signs[1:])]
        factors = [4-u for u in types]
        codes = set()
        for (a, q), word in zip(fractions, words):
            r = [(a*h + q//2) % q - q//2 for h in weights]
            w = [2*y-u*x for x, y, u in zip(r, r[1:], types)]
            energy = sum(x*x for x in r)
            assert 425*energy >= q*q
            minimum = min(minimum, energy / (q*q))
            flags = revealed = 0
            next_free = 0
            nonzero = False
            for j, factor in enumerate(factors):
                assert (w[j] - (a*factor << (j+1))) % q == 0
                if j:
                    prior = factors[j-1]
                    diff = 2*factor*w[j-1] - prior*w[j]
                    assert diff % (q*gcd(factor, prior)) == 0
                    nonzero |= diff != 0
                distance = abs((w[j]+q//2) % q - q//2)
                if j >= next_free and 25*distance >= 6*q:
                    flags |= 1 << j
                    revealed |= 3 << (length+5-j)
                    next_free = j+2
            assert nonzero
            assert 5*625*energy >= flags.bit_count()*36*q*q
            codes.add((flags, word & (revealed | 127)))
            tested += 1
        assert len(codes) == len(words)
    print("Fractions, short mask-frequency pairs, minimum energy:",
          len(fractions), tested, minimum)


def inverted(m, modulus, primes):
    """Recover the coprime counts from the product of the pair transforms."""
    count = m//2 - 1
    frequencies = np.arange(modulus)
    roots = np.exp(2j * np.pi * frequencies / modulus)
    ramanujan = np.ones(modulus, dtype=np.int64)
    for p in primes:
        ramanujan *= np.where(frequencies % p == 0, p-1, -1)
    for mask in range(1 << count):
        signs = [-1 if mask & (1 << j) else 1 for j in range(count)]
        base, weights = paired_coefficients(m, signs)
        spectrum = ramanujan / modulus
        for weight in weights:
            stride = (weight << m) % modulus
            spectrum = spectrum * (1 + roots[(stride * frequencies) % modulus])
        for sign in (1, -1):
            start = ((base << m) + sign) % modulus
            value = np.sum(spectrum * roots[(start * frequencies) % modulus])
            assert abs(value - round(value.real)) < 1e-8
            yield (mask, sign), round(value.real)


def mask_controls():
    for m in (12, 16, 20):
        count = m//2 - 1
        passed = Counter()
        deeper = Counter()
        for k in range((1 << (m-1)) + 1, 1 << m, 2):
            reflected = int(f"{k:0{m}b}"[::-1], 2)
            mask = ((k ^ reflected) >> 1) & ((1 << count)-1)
            for sign in (1, -1):
                n = (k << m) + sign
                if gcd(n, 15) == 1:
                    passed[mask, sign] += 1
                    if gcd(n, 77) == 1:
                        deeper[mask, sign] += 1
        assert all(passed[key] == c for key, c in inverted(m, 15, (3, 5)))
        assert all(deeper[key] == c for key, c in inverted(m, 1155, (3, 5, 7, 11)))
        assert len(passed) == 2 << count
        print("m, mask-signs, inputs, min survival at 3 and 5, survivors through 11:",
              m, len(passed), 2 << (2*count), min(passed.values()) / (1 << count),
              deeper.total())


def exp_negative_upper(x):
    """Use only positive terms to lower-bound exp(x)."""
    total = term = Fraction(1)
    for j in range(1, 65):
        term *= x/j
        total += term
    return 1/total


def mass(bits):
    block = bits + 7
    length = 2 * (block + 1)
    windows = PAIRS // length
    common = Fraction(314, 100)**2 * windows / 2
    zero = exp_negative_upper(common * 2 / 425)
    flagged = exp_negative_upper(common * Fraction(6, 25)**2 / 5)
    first = 4 * (length-1) * flagged
    assert first < 1
    total = 128 * (zero + first/(1-first))
    # Divide by survival at 3 and 5 and use the largest coefficient
    # of the indicator of coprimality to 15.
    conditional = total * Fraction(32, 15)
    print("b, windows, unflagged term, flagged terms, conditional mass upper:",
          bits, windows, float(128*zero), float(128*first/(1-first)), float(conditional))
    return conditional


def project():
    # Every h_i is a unit modulo 5. At 3 either k=0 or one bit suffices.
    assert Fraction(81, 100)**16 * 4 < Fraction(1, 4)
    assert 2*Fraction(6, 25) + Fraction(5, 256) < Fraction(1, 2)
    assert 5*15 < 2**7
    reciprocal = reciprocal_product_bound()
    d = SIEVE_BITS * TERMS
    discrepancy = mass(d)
    expected = Fraction(15, 8) / reciprocal
    lower = expected - Fraction(5**TERMS, factorial(TERMS)) - (d+1)*discrepancy
    assert lower > Fraction(15, 8*64)
    print("Conditional and raw survival floors:", float(lower), float(lower/4))
    bits = 100_000
    delta = mass(bits)
    cap = (1 + delta) * Fraction(15, 2) / (bits * LO * lower)
    prior = exp(0.5772156649015329) * SIEVE_BITS / (2*M)
    print("Prime fraction upper, relative to heuristic, 12 draws:",
          float(cap), float(cap)/prior, float(cap*12))
    assert cap < Fraction(1, 100) and cap < 10_000 * prior


def main():
    start = process_time()
    short_control()
    mask_controls()
    project()
    print("CPU seconds:", process_time() - start)


if __name__ == "__main__":
    main()
