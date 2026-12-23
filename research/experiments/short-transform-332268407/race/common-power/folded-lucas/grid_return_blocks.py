"""Aggregate the screened Proth grid with a common ternary block."""

from fractions import Fraction
from hashlib import sha256
from itertools import product
from math import gcd, isqrt, prod
from random import Random
from statistics import median
import sys
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz, nmod_poly

from grid_return_control import DIGEST, SCREEN, SURVIVORS
from grid_return_derivative import EXCLUSIONS
from grid_return_supply import BLOCKS, H, M, make_grid, primes_through
from proth_interval_kummer import binomial


C = 105 << 21
J = 209_590_712
PRECISION = 80
BASE = 3**15
FIELD = 11_459_311
RADIX = 4 * FIELD
LIMIT = SURVIVORS
R = 3**(2 * PRECISION - 2)


def weight(i):
    powers = [pow(i, k, FIELD) for k in range(1, 5)]
    return 1 + BASE * sum(x * RADIX**j for j, x in enumerate(powers))


def decode(value):
    tag, count = divmod(value, BASE)
    if count > 4:
        return count, None
    sums = [0]
    for _ in range(count):
        tag, digit = divmod(tag, RADIX)
        sums.append(digit % FIELD)
    elementary = [1]
    for k in range(1, count + 1):
        s = sum((-1)**(j - 1) * elementary[k - j] * sums[j] for j in range(1, k + 1))
        elementary.append(s * pow(k, -1, FIELD) % FIELD)
    coeffs = [(-1)**k * v for k, v in enumerate(elementary)]
    polynomial = nmod_poly(coeffs[::-1], FIELD)
    hits = sorted(int(root) for root, _ in polynomial.roots())
    assert len(hits) == count and all(0 <= i < LIMIT for i in hits)
    assert sum(map(weight, hits)) == value
    return count, hits


def scales(period):
    return [q for q in primes_through(65536) if q > 5 and pow(3, period, q) == 1][::-1]


def choose_scale(target, factors):
    # target is floor(3^J / lower bound for n).
    odd = 1
    for p in factors:
        if odd * p <= target:
            odd *= p
    return odd << (target // odd).bit_length()


def top_parameters(n, a, rank):
    # Only n modulo a*3^PRECISION is needed.
    modulus = 3**PRECISION
    multiple = 2 * pow(n, -1, a) % a
    b = multiple * n - 1
    denominator = a * n
    offset = (weight(rank) - b * pow(denominator, -1, modulus)) % modulus
    return b, denominator, offset


def aggregate_word(n, a, rank, e, c, j):
    # Independent direct calculation with the two original rational tops.
    # The reduced binomial index is 3^(r-1). Do not test primality here.
    r = PRECISION
    precision = 3**(2 * r - 1)
    block = 3**c - 1
    adjustment = 3**(c - j)
    b, q, offset = top_parameters(n, a, rank)
    assert (b + 1) % n == 0 and b % a == 1 and block % a == 0
    assert 4 * 3**(2 * r - 2) < a and 2 * 3**j < 2 * q < 5 * 3**j
    assert e % c == 0 and c > j + 4 * r
    numerator = b + q * offset

    def low_top(u, v):
        assert u > 0
        shift = e - 2 * r + 2
        carry = -u * pow(3, -shift, v) % v
        # At e = c the unreduced numerator may exceed 3^shift. Account
        # for the integer part when choosing the least ternary residue.
        whole = 0
        if shift < u.bit_length():
            whole = (carry + u // 3**shift) // v
        return (whole - carry * pow(v, -1, precision)) % precision

    before = low_top(numerator, q)
    after = low_top(numerator * block - adjustment * q, q * block)
    bottom = 3**(r - 1)
    # Equal tops cancel. Across a cut Pascal's identity gives one.
    hit = (after - before) % precision
    assert hit in (0, 1)
    if hit:
        assert (before + 1) % (3**(2 * r - 2)) == 0
    if "--factorials" in sys.argv:
        assert (binomial(after, bottom, r) - binomial(before, bottom, r)) % (3**r) == hit
    # Binom(alpha,K+1) = Binom(alpha,K)*(alpha-K)/(K+1).
    top_word = numerator * pow(q, -1, 3**r) % (3**r)
    return hit, hit * top_word % (3**r)


def compressed_word(n, a, rank, exponent, limit):
    # Reconstruct the carry modulo a*n using one power at modulus n.
    x = pow(3, -exponent, n)
    h = x + n * ((-1 - x) * pow(n, -1, a) % a)
    q = a * n
    crossing = ((R * h % q) * limit + R * q) // (q * limit)
    return crossing * weight(rank)


def small_read():
    h, m, c, j = 2**36 - 1, 110, 1680, 251
    e = h << (m - 1)
    small = prod(primes_through(65536))
    factors = scales(c)
    # All d | 2^36-1 with d = 1 mod 3, screened as in the large grid.
    blocks = (5, 7, 13, 19, 37, 73, 109)
    assert h == 27 * prod(blocks)
    labels = sorted(d for choice in product(*[(1, p) for p in blocks])
                    if (d := prod(choice)) % 3 == 1 and gcd(1 + (d << m), small) == 1)
    numbers = [1 + (d << m) for d in labels]
    truth = [i for i, n in enumerate(numbers) if fmpz(n).is_prime()]
    assert [labels[i] for i in truth] == [37, 73, 949, 6973057]
    assert all(bool(fmpz(n).is_prime()) == (pow(3, (n-1)//2, n) == n-1)
               for n in numbers)
    selected = [choose_scale(3**j // n, factors) for n in numbers]
    for exponent in (e // 2, e, 2 * e):
        start = process_time()
        answers = [aggregate_word(n, a, i, exponent, c, j)
                   for i, (n, a) in enumerate(zip(numbers, selected))]
        count = sum(x for x, _ in answers) % (3**PRECISION)
        value = sum(y for _, y in answers) % (3**PRECISION)
        compact = [compressed_word(n, a, i, exponent, 3**j)
                   for i, (n, a) in enumerate(zip(numbers, selected))]
        assert compact == [y for _, y in answers]
        actual, hits = decode(value)
        assert count == actual and hits == (truth if exponent == e else [])
        print("Coefficient at exponent ratio, value, ranks, seconds",
              Fraction(exponent, e), value, hits, process_time() - start)
    limit = 3**j

    def read_batch():
        word = sum(compressed_word(n, a, i, e, limit)
                   for i, (n, a) in enumerate(zip(numbers, selected)))
        return decode(word % (3**PRECISION))[1]

    def direct_batch():
        return [i for i, n in enumerate(numbers) if pow(3, (n-1)//2, n) == n-1]

    times = {read_batch: [], direct_batch: []}
    for trial in range(8):
        for run in (reversed(times) if trial % 2 else times):
            start = process_time()
            for _ in range(20):
                assert run() == truth
            times[run].append((process_time() - start) / 20)
    read, direct = median(times[read_batch]), median(times[direct_batch])
    print("Labels, CPU seconds with decoding, direct, ratio", len(numbers), read, direct, read / direct)


def orbit(alpha, c, length):
    # Rational exponent after each block of c zero ternary sections.
    result = []
    base = 3**c
    for _ in range(length):
        r, s = alpha.numerator, alpha.denominator
        residue = r * pow(s, -1, base) % base
        alpha = (alpha - residue) / base
        result.append(alpha)
    return result


def section_dimensions():
    # Count rank in the independent W^alpha basis over the field of three elements.
    c, n, j = 24, 4097, 15
    gamma = Fraction(-3**(c - j), 3**c - 1)
    for a in (4096, 6481):
        b = n * (2 * pow(n, -1, a) % a) - 1
        before = Fraction(b, a * n)
        first = orbit(before, c, 641)
        second = orbit(before + gamma, c, 641)
        assert set(first).isdisjoint(second)
        period = first[1:].index(first[0]) + 1
        assert second[period] == second[0] and len(set(first[:period])) == period
        predicted = next(i for i in range(1, 641) if pow(3, c * i, a * n) == 1)
        assert period == predicted
        print("Scale and rank after one block", a, period)

    # For the sum, reduce rows using the actual rational exponents as columns.
    cases = [(449, 103696), (833, 51848), (2369, 23944)]
    rows = [dict() for _ in range(300)]
    common = nmod_poly([1], 3)
    for n, a in cases:
        assert 3**16 < n * a < 3**17 and (3**c - 1) % a == 0
        b = n * (2 * pow(n, -1, a) % a) - 1
        beta = Fraction(b, a * n)
        period = next(i for i in range(1, 300) if pow(3, c * i, n) == 1)
        poly = nmod_poly([-1] + [0] * (period - 1) + [1], 3)
        common = (common * poly) // common.gcd(poly)
        for coefficient, top in ((-1, beta), (1, beta - Fraction(3**(c - 16), 3**c - 1))):
            for row, exponent in zip(rows, orbit(top, c, len(rows))):
                row[exponent] = (row.get(exponent, 0) + coefficient) % 3
    pivots = {}
    for row in rows:
        while row:
            key = min(row)
            if key not in pivots:
                pivots[key] = row
                break
            basis = pivots[key]
            scale = row[key] * basis[key] % 3
            for exponent, value in basis.items():
                row[exponent] = (row.get(exponent, 0) - scale * value) % 3
                if not row[exponent]:
                    del row[exponent]
    assert len(pivots) == common.degree() == 242
    print("Aggregate rank after one block", len(pivots))


def independent_checks():
    # Exercise the first possible exponent, where the rational numerator
    # in the corrected top is larger than the block used for reduction.
    c, j = 840, 169
    factors = scales(c)
    for i, n in enumerate((17, 65)):
        a = choose_scale(3**j // n, factors)
        bit = int(pow(3, c, n) == n - 1)
        assert bit == 1 - i
        assert aggregate_word(n, a, i, c, c, j) == (bit, bit * weight(i))
        assert compressed_word(n, a, i, c, 3**j) == bit * weight(i)
    print("First-block hit and miss verified")
    rng = Random(417)
    for k in range(5):
        for _ in range(150):
            ranks = sorted(rng.sample(range(LIMIT), k))
            value = sum(weight(i) for i in ranks)
            assert value.bit_length() <= 127 and decode(value) == (k, ranks)
    print("Decoder samples", 750)
    primes = composites = 0
    for m in range(4, 12):
        for d in range(1, min(1 << m, 160), 2):
            n = (d << m) + 1
            if n % 3 != 2:
                continue
            x = 3
            while x not in (1, n - 1):
                x = x * 3 % n
            assert (x == n - 1) == bool(fmpz(n).is_prime())
            if x == n - 1:
                primes += 1
            else:
                composites += 1
    print("Full subgroup enumeration, primes and composites", primes, composites)


def current_mask(rows, cols):
    raw = SCREEN.read_bytes()
    assert sha256(raw).hexdigest() == DIGEST
    mask = np.frombuffer(raw, dtype=np.uint8).reshape(len(rows), len(cols) // 8)
    for i, j, p in EXCLUSIONS:
        assert fmpz(p).is_prime() and (rows[i] * cols[j] * pow(2, M, p) + 1) % p == 0
        assert not mask[i, j // 8] & (1 << (j % 8))
    assert int(np.bitwise_count(mask).sum()) == LIMIT
    return mask


def full_parameters():
    ctx.prec = 850
    rows, cols = make_grid()
    mask = current_mask(rows, cols)
    assert not mask[0, 0] & 1 and rows[0] * cols[0] == 1 and rows[1] >= 7 and cols[1] >= 7
    assert LIMIT < BASE and LIMIT < FIELD and all(FIELD % p for p in range(2, isqrt(FIELD) + 1))
    assert BASE * RADIX**4 < 3**PRECISION
    assert H % 105 == 0 and C == 2**21 * 105 and C > J + 4 * PRECISION
    factors = scales(C)
    size = int((arb(3)**J / arb(2)**M).floor().unique_fmpz())
    largest = H // 135
    assert size > (largest + 1) * 4 * 3**(2 * PRECISION - 2)
    buckets = {}
    for shift in range(largest.bit_length() - 2):
        for leading in range(4, 8):
            lower = leading << shift
            if lower > largest:
                continue
            a = choose_scale(size // lower, factors)
            assert gcd(a, 15) == 1
            assert a > 4 * 3**(2 * PRECISION - 2) and pow(3, C, a) == 1
            assert size < a * lower <= 2 * size
            assert (a & -a) <= 2**23
            buckets[lower] = a
    print("Scale buckets, distinct scales, min and max bits", len(buckets), len(set(buckets.values())),
          min(buckets.values()).bit_length(), max(buckets.values()).bit_length())
    ends = np.bitwise_count(mask).sum(axis=1, dtype=np.int64).cumsum()
    print("Positions after exclusions", ends[-1])
    examples = [0, 1, LIMIT // 3, LIMIT // 2, LIMIT - 1]
    checked = []
    for rank in examples:
        i = int(ends.searchsorted(rank, side="right"))
        offset = rank - (int(ends[i-1]) if i else 0)
        j = int(np.flatnonzero(np.unpackbits(mask[i], bitorder="little"))[offset])
        d = rows[i] * cols[j]
        shift = d.bit_length() - 3
        a = buckets[(d >> shift) << shift]
        # Work only with the modulus needed for the tag. No full-size n here.
        modulus = a * 3**PRECISION
        n = (1 + d * pow(2, M, modulus)) % modulus
        b, q, adjustment = top_parameters(n, a, rank)
        assert gcd(a, n) == 1 and (b + 1) % n == 0 and (b - 1) % a == 0
        assert (b * pow(q, -1, 3**PRECISION) + adjustment) % (3**PRECISION) == weight(rank)
        checked.append((i, j))
    print("Synthetic positions", checked)
    for count in range(6):
        total = sum(weight(x) for x in examples[:count]) % (3**PRECISION)
        assert decode(total) == (count, examples[:count] if count <= 4 else None)


def rank_bounds():
    # Count possible reduced ratios above one, respecting the mod-3 sign.
    ratios = ((5 * 3**25 - 3**22) // 2 - 1) // 2
    positive, negative = 1, 0
    for factor in BLOCKS:
        choices = 5 if factor == 5 else 3
        if factor % 3 == 1:
            positive, negative = choices * positive, choices * negative
        else:
            same = 3 if factor == 5 else 1
            positive, negative = same * positive + 2 * negative, same * negative + 2 * positive
    assert positive == 2 * ratios + 1
    assert (H // 27).bit_length() == 356
    lcm_bits = LIMIT * M - ratios * 356
    lower = arb(lcm_bits) / (C * arb(3).log() / arb(2).log() + 1)
    assert lower > 8_624_896
    assert arb(M) * arb(2).log() / arb(3).log() > 209_590_327
    print("Ratio count, lcm bits above, block rank at least, all-digit rank at least",
          ratios, lcm_bits, 8_624_897, LIMIT * 209_590_328)
    assert M - 21 == 332_192_789 and C % 2**22 == 2**21


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the arithmetic checks")
    ctx.threads = 1
    section_dimensions()
    small_read()
    independent_checks()
    full_parameters()
    rank_bounds()
