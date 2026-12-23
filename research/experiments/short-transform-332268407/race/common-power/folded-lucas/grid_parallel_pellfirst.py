"""Replay the product grid, verify the common exponent on controls and price dense residues."""

from hashlib import sha256
from math import ceil, expm1, log, log1p, prod
from statistics import median
from time import process_time

import gmpy2 as gmp
import numpy as np
from flint import arb, ctx, fmpz, fmpz_mpoly_ctx

from grid_strip_holdout import small_primes

B = 206_756_550
S = 125_436_326
F_BITS = 88_835_278
LIMIT = 4096
MASK_DIGEST = "9ee924d3997b40e72a2dae672dbd197da9cbd97e787c1048316581c59e2ead12"


def products(primes, bits):
    """Squarefree subset products, strictly below 2**bits."""
    values = [1]
    for p in primes:
        last = ((1 << bits) - 1) // p
        values.extend([p * x for x in values if x <= last])
    return sorted(values)


def axes(primes, bits, length):
    values = products(primes, bits)
    result = []
    for residue in (1, 2):
        selected = [x for x in values if x % 3 == residue][:length]
        assert len(selected) == length
        result.append(np.array(selected, dtype=np.int64))
    print(
        "Axis products, selected endpoints", len(values), [(int(x[0]), int(x[-1])) for x in result]
    )
    return result


def strike_support(live, rows, cols, p, residue):
    """For p dividing A only denominators divisible by p can give a hit."""
    if not residue:
        return 0
    ri = np.flatnonzero(rows % p == 0)
    ci = np.flatnonzero(cols % p == 0)
    assert not (ri.size and ci.size)
    if ri.size:
        i, j = np.nonzero(((rows[ri, None] // p % p) * (cols % p)) % p == residue)
        i = ri[i]
    elif ci.size:
        i, j = np.nonzero(((rows[:, None] % p) * (cols[ci] // p % p)) % p == residue)
        j = ci[j]
    else:
        return 0
    np.bitwise_and.at(live, (i, j // 64), ~(np.uint64(1) << (j % 64).astype(np.uint64)))
    return len(i)


def numerator(modulus):
    return pow(2, S, modulus) * (1 + pow(2, B, modulus)) % modulus


def screen(rows, cols, support):
    words = len(cols) // 64
    live = np.full((len(rows), words), np.iinfo(np.uint64).max, dtype=np.uint64)
    positions = np.arange(len(cols))
    bits = np.uint64(1) << (positions % 64).astype(np.uint64)
    ordinary = special = 0
    for p in small_primes(LIMIT):
        if p <= 3:
            continue
        target = -numerator(p) % p
        if not target:
            assert p in support
            special += strike_support(live, rows, cols, p, -numerator(p * p) // p % p)
            continue
        # No row or column has a zero residue since its primes divide A.
        inv = np.array([0] + [pow(x, -1, p) for x in range(1, p)], dtype=np.int64)
        needed = target * inv[rows % p] % p
        buckets = np.zeros((p, words), dtype=np.uint64)
        residues = cols % p
        np.bitwise_or.at(buckets, (residues, positions // 64), bits)
        ordinary += int(np.bincount(residues, minlength=p)[needed].sum())
        live &= ~buckets[needed]
    count = int(np.bitwise_count(live).sum())
    edges = np.flatnonzero(live.ravel())[[0, -1]]
    first, last = map(int, live.ravel()[edges])
    offsets = ((first & -first).bit_length() - 1, last.bit_length() - 1)
    ends = []
    for word, offset in zip(edges, offsets, strict=True):
        i, j = divmod(int(word), words)
        ends.append(int(rows[i]) * int(cols[64 * j + offset]))
    print(
        "Live, first and last a, all incidences, incidences at p|a",
        count,
        ends,
        ordinary + special,
        special,
    )
    return live


def price(count):
    reference = prod(p / (p - 1) for p in small_primes(LIMIT)) / ((B + S - 32) * log(2))
    k = ceil(-log(2) / log1p(-reference))
    print(
        "Illustrative density, tests, model chance", reference, k, -expm1(log1p(-reference) * count)
    )
    for size in (k, count):
        width = size * (B + S - 64) / 8
        years = width * (B + S - 1) / (320e9 * 365 * 86400)
        print("Labels, decimal TB per state, dense write years", size, width / 1e12, years)


def correction(support, total, extended):
    """Estimate the effect of known numerator primes and enclose the tail product."""
    survival = prod((p - 1) / p for p in support if p > LIMIT)
    print(
        "Extra numerator primes, measured relative survival",
        sum(p > LIMIT for p in support),
        extended / total / survival,
    )
    # Each divisor d of B/2 describes a possible order 4d of 2 modulo a numerator prime.
    divisors = [(1, 1)]
    for prime, exponent in ((3, 5), (5, 2), (7, 1), (11, 1), (13, 1), (17, 1)):
        divisors.extend(
            [
                (d * prime**i, phi * (prime - 1) * prime ** (i - 1))
                for d, phi in divisors
                for i in range(1, exponent + 1)
            ]
        )
    assert len(divisors) == 288 and max(divisors)[0] == B // 2
    bound = arb(0)
    for d, phi in divisors:
        n = (2 * phi + 3) // 21
        start = ((1 << 21) + 4 * d - 1) // (4 * d)
        bound += (arb(2 * n) / (2 * start - 1)).log1p() / (4 * d)
    assert bound.exp() < arb("1.007145")
    print("Remaining numerator prime boost at most", bound.exp())


def full_grid():
    assert S % 2 == 0 and B % 4 == 2 and S <= B < 2 * S - 1
    support = [p for p in small_primes(1 << 21) if p % 4 == 1 and pow(2, B, p) == p - 1]
    assert len(support) == 219
    rows = axes(support[::2], 33, 8192)
    cols = axes(support[1::2], 31, 4096)
    masks = sha256()
    total = extended = 0
    for row, col, expected in zip(rows, reversed(cols), (10_338_246, 10_319_288), strict=True):
        lo, hi = int(row[0]) * int(col[0]), int(row[-1]) * int(col[-1])
        assert 1 < lo <= hi < 2**64
        digits = []
        for a in (hi, lo):
            assert a % 3 == 2 and numerator(a) == 0
            # N lies between 2^(B+S)/a and (1+2^-120) times that value.
            main = (B + S) * arb(2).log() - arb(a).log()
            digits.append(
                1 + int(((main + arb(0, arb(2) ** -120)) / arb(10).log()).floor().unique_fmpz())
            )
        assert digits[0] > 100_000_000
        print("Denominator range and digit range", lo, hi, digits)
        live = screen(row, col, support)
        masks.update(live.astype("<u8", copy=False).tobytes())
        assert np.bitwise_count(live).sum() == expected
        total += expected
        for p in support:
            if p > LIMIT:
                strike_support(live, row, col, p, -numerator(p * p) // p % p)
        extended += int(np.bitwise_count(live).sum())
    assert masks.hexdigest() == MASK_DIGEST
    assert extended == 20_655_231
    print("Mask SHA-256", masks.hexdigest())
    print("Live after 4096, after all 219 numerator primes", total, extended)
    correction(support, total, extended)
    price(total)


def aggregate_controls(b, s):
    assert b % 2 == s % 2 == 0 and s <= b < 2 * s - 1
    step = (1 + (1 << b)) << s
    support = [p for p in small_primes(LIMIT) if p % 4 == 1 and pow(2, b, p) == p - 1]
    labels = [1 + step // a for a in products(support, 40) if a % 3 == 2]
    assert len(labels) == len(set(labels)) and min(labels) > 2**40
    assert all(n % 12 == 5 for n in labels)
    known = [n for n in labels if fmpz(n).is_prime()]
    assert (len(labels), len(known)) == {90: (125, 7), 210: (214, 1)}[b]
    product = gmp.mpz(prod(labels))
    expected = prod(known)
    times = []
    for _ in range(3):
        start = process_time()
        individual = prod(n for n in labels if gmp.powmod(3, (n - 1) // 2, n) == n - 1)
        middle = process_time()
        value = gmp.powmod(3, step // 2, product)
        pooled = gmp.gcd(value + 1, product)
        end = process_time()
        times.append((middle - start, end - middle))
        assert individual == expected == pooled
    for v in (3, 5, 7, 15, 2311):
        assert gmp.gcd(gmp.powmod(value, v, product) + 1, product) == expected
    separate, shared = map(median, zip(*times, strict=True))
    print(
        "b, s, labels, primes, separate and pooled seconds, ratio",
        b,
        s,
        len(labels),
        len(known),
        separate,
        shared,
        shared / separate,
    )


def identities():
    """Check the two eliminations including the residual in the split equation."""
    u, j, a, w, r, f = fmpz_mpoly_ctx.get(("u", "j", "a", "w", "r", "f")).gens()
    k = j * u - w
    residual = f * k - a * u**2 + r * u + j
    scaled = f * j**2 * k - a * w**2 + r * w * j
    assert scaled == k * (2 * a * w + a * k - r * j) - j**3 + j**2 * residual
    assert f * j**2 * scaled - 2 * a**2 * w**3 == (
        2 * a * w * (scaled - r * w * j)
        + f * (a * j**2 * k**2 - r * j**3 * k - j**5 + j**4 * residual)
    )


def witness_bounds(b, s, f, max_a):
    """Bound all error terms uniformly for odd 1 < a <= max_a."""
    w, r = b + s - 3 * f, s - f
    c, d, g = 2 * w - f, w + r - f, 3 * w - 2 * f
    assert 0 < r < f <= s <= b and 0 < w < 3 * r and w % 3
    assert max(2 * r - 2, w) < f - 1
    assert min(c, d, g) > 0 and g % 2 == 0
    two = arb(2)
    j = 2 * two**w * (arb(max_a) / two**f).sqrt()
    assert j**3 < two**w and j * two**r < two**w and 4 * max_a * two**c < two**w
    error = (
        40 * max_a**3 * two ** (4 * w - 3 * f)
        + 24 * max_a**2 * two ** (r + c + g // 2 - f)
        + 1024 * max_a**5 * two ** (5 * g // 2 - f)
    )
    assert error < 1
    assert c >= g + 1 and 2 * d >= g + 1
    assert 5 * (g + 1) < 4 * min(r, w) and 8 * d > 5 * (g + 1) and (g + 1) % 11
    print("Witness f, w, r, c, d, g, error", f, w, r, c, d, g, error)


def witness_controls():
    identities()
    witness_bounds(B, S, F_BITS, 1 << 64)
    for b, expected in ((706, True), (710, False)):
        s, f, a = 438, 308, 5
        witness_bounds(b, s, f, a)
        step = (1 + (1 << b)) << s
        assert step % a == 0
        n = 1 + step // a
        w = pow(3, step >> f, n)
        passed = pow(w, 1 << (f - 1), n) == n - 1
        assert passed == expected == bool(fmpz(n).is_prime())
        assert passed == (gmp.powmod(3, (n - 1) // 2, n) == n - 1)
        print("Witness bits and result", n.bit_length(), passed)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    ctx.threads = 1
    ctx.prec = 144
    start = process_time()
    witness_controls()
    aggregate_controls(90, 50)
    aggregate_controls(210, 110)
    full_grid()
    print("CPU seconds", process_time() - start)
