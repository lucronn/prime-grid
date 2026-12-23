"""Read all Proth flags from the pole of a single binary reciprocal-digit stream."""

from fractions import Fraction
from hashlib import sha256
from math import isqrt, prod
from time import process_time

import numpy as np
from flint import ctx, fmpz, nmod_poly

from grid_return_control import DIGEST, SCREEN, SURVIVORS
from grid_return_spectrum import search
from grid_return_supply import BLOCKS, H, M, make_grid


def translated(poly):
    """Represent poly(1+X) as packed bits, using the binary Pascal transform."""
    n = 1 << max(0, (poly.bit_length() - 1).bit_length())
    all_bits = (1 << n) - 1
    step = 1
    while step < n:
        low = all_bits // ((1 << step) + 1)
        poly ^= (poly >> step) & low
        step *= 2
    return poly


def pole_read(words, width, m, stride):
    # The words are the numerator blocks over 1+X^(stride*period).
    # Its unit at X=1 has first term 1 and a gap of at least stride.
    numerator = 0
    for j, word in enumerate(words):
        numerator ^= int(word) << (stride * j)
    at_one = translated(numerator)
    length = stride * len(words)
    denominator_order = length & -length
    top = stride << (m - 1)
    if not at_one:
        return None if stride == 1 else 0
    pole = denominator_order - ((at_one & -at_one).bit_length() - 1)
    if stride == 1:
        return top - pole if pole > top - width else None
    assert stride == width and pole <= top
    if pole <= top - width:
        return 0
    return (at_one >> (denominator_order - top)) & ((1 << width) - 1)


def rational_stream(labels, m):
    # Multiply factors (1+z^n)+eps*(1+X)^i with eps^2=0.
    width = 1 << (len(labels) - 1).bit_length()
    z = nmod_poly([0, 1], 2)
    denominator = z**0
    numerators = [z*0] * width
    for i, n in enumerate(labels):
        monomial = z**n
        tag = translated(1 << i)
        updated = []
        for k, numerator in enumerate(numerators):
            part = numerator * (1 + monomial)
            if tag >> k & 1:
                part += denominator
            updated.append(part)
        numerators = updated
        denominator *= 1 + monomial
    y = z**(1 << m)
    denominator *= 1 + y
    numerators = [y*p for p in numerators]
    order = denominator.degree()
    reverse = denominator.reverse()
    inverse = denominator.inverse_series_trunc(order)
    values = np.zeros(order, dtype=np.uint8)
    assert width <= 8
    for k, numerator in enumerate(numerators):
        initial = (numerator * inverse).truncate(order)
        values[:len(initial)] ^= np.asarray(initial.coeffs(), dtype=np.uint8) << k
    state = z
    cycle = []
    while True:
        # XOR packed words to avoid carries between lanes.
        support = np.flatnonzero(np.asarray(state.coeffs(), dtype=np.uint8))
        cycle.append(int(np.bitwise_xor.reduce(values[support])))
        state = state**3 % reverse
        if state == z:
            break
    return [a ^ b for a, b in zip(cycle, cycle[1:] + cycle[:1])]


def verify_stream(m, ds):
    labels = [1 + (d << m) for d in ds]
    assert all(d % 6 == 1 and d < 1 << m for d in ds)
    width = 1 << (len(labels)-1).bit_length()
    origin = process_time()
    words = rational_stream(labels, m)
    mask = pole_read(words, width, m, width)
    first = pole_read(words, width, m, 1)
    elapsed = process_time() - origin

    # Independent long division checks every pooled coefficient.
    residues = ds.copy()
    reference = 1
    for word in words:
        desired, reference = divmod(3*reference, 1 << m)
        wanted = 0
        for i, n in enumerate(labels):
            digit, residues[i] = divmod(3*residues[i], n)
            if (digit == 1) != (desired == 1):
                wanted ^= 1 << i
        assert translated(word) == wanted
    assert residues == ds and reference == 1
    truth = [int(fmpz(n).is_prime()) for n in labels]
    start = process_time()
    for _ in range(100):
        direct = [int(pow(3, (n-1)//2, n) == n-1) for n in labels]
    direct_time = (process_time() - start)/100
    assert truth == direct
    assert mask == sum(flag << i for i, flag in enumerate(truth))
    assert first == next((i for i, flag in enumerate(truth) if flag), None)
    print("m, labels, period, mask, first, pooled and direct seconds",
          m, labels, len(words), mask, first, elapsed, direct_time)


def rank_to_multiplier(i):
    assert 0 <= i < 3*2**24
    bits, fives = divmod(i, 3)
    others = [p for p in BLOCKS if p not in (5, 11)]
    d = 5**fives * prod(p for j, p in enumerate(others) if bits >> j & 1)
    return d if d % 3 == 1 else d*11


def full_grid():
    rows, cols = make_grid()
    assert BLOCKS[0] == 5 and 11 in BLOCKS[:13]
    assert len(BLOCKS) == 26 and all(x%3 == 1 for x in BLOCKS[13:])
    assert len(rows) == 3*2**11 and len(cols) == 2**13
    assert sorted(rank_to_multiplier(i) for i in range(len(rows))) == rows
    assert sorted(rank_to_multiplier(i * len(rows)) for i in range(len(cols))) == cols
    assert len(rows)*len(cols) == 3*2**24
    assert rank_to_multiplier(3*2**24-1) == H // (27*11)
    assert M-1 > 110_731_054 + 26
    print("Tag bits, labels, log2 pole at index zero for two strides", 26, len(rows)*len(cols), M-1, M+25)


def alignment():
    j = 419_180_657
    power = fmpz(3)**j
    frac = int((power >> (M-16)) % 65536)
    scale = int(power >> (2*M-16))
    assert (frac, scale) == (63002, 339407)
    del power

    def low(d):
        return (Fraction(frac) - Fraction(scale+1, d)) / 65536

    def high(d):
        return (frac+1 - scale / (Fraction(d)+Fraction(1, 2**128))) / 65536

    assert Fraction(1,9) < low(7) < high(7) < Fraction(2,9)
    assert Fraction(8,9) < low(325) and frac+1 < 65536

    rows, cols = make_grid()
    raw = SCREEN.read_bytes()
    assert sha256(raw).hexdigest() == DIGEST
    assert int.from_bytes(raw, "little").bit_count() == SURVIVORS
    small = []
    for i, a in enumerate(rows):
        if a >= 325:
            break
        for j_col, b in enumerate(cols):
            if a*b >= 325:
                break
            if raw[1024*i + j_col//8] & (1 << (j_col % 8)):
                small.append(a*b)
    assert small == [7] and rank_to_multiplier(3) == 7
    row_seven = rows.index(7)
    assert all((row, col) != (row_seven, 0) for row, col, _ in search())

    limit = 2**23
    primes = bytearray([1])*limit
    for p in range(2, isqrt(limit)+1):
        if primes[p]:
            primes[p*p::p] = bytes((limit-1-p*p)//p+1)
    assert all((7 * pow(2, M, p) + 1) % p for p in range(3, limit, 2) if primes[p])
    print("Common mask digits, first difference, first index", j+1, j+2, 3)
    print("Zero packed prefix bits, first word", (j+1)*2**26, translated(1<<3))
    print("No prime divisor for d=7 below", limit)


if __name__ == "__main__":
    ctx.threads = 1
    for m, ds in ((4, [1, 7]), (4, [1, 13]), (4, [13, 1, 7]), (6, [1, 7]), (6, [1, 13])):
        verify_stream(m, ds)
    full_grid()
    alignment()
