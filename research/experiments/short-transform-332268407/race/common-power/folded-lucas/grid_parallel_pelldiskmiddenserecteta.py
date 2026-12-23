"""E(q)^4 coefficient criterion and zero-section support on the 2,3 rectangle."""

from math import isqrt
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_parallel_pelldiskmiddenserectangle import SIDE, A, B, prime_range
from grid_parallel_sqjointcm import euler

STRIPPED = 166_096_404
RANDOM_BITS = 184


def bounds():
    log2 = arb(2).log()
    minimum = A - 1 + (B - 1) * arb(3).log() / log2
    maximum = A + 4 * (SIDE - 1) + (B + 4 * (SIDE - 1)) * arb(3).log() / log2
    assert SIDE == 2**13 and STRIPPED <= A - 1
    cut = STRIPPED - 1
    assert minimum > 2 * cut + arb(18).log() / log2
    assert maximum < 332_277_507
    # 6k+1 throughout the grid, and 1+12 H² for the early section.
    bits = 332_277_508
    small = len(prime_range(2, 2**20))
    assert small == 82025
    divisor_bits = (bits + 19) // 20 + 5 * small
    coefficient_bits = bits // 2 + divisor_bits + 2
    assert coefficient_bits < 2**20 * (RANDOM_BITS - 1)
    # Rosser–Schoenfeld lower and upper bounds on counts of primes.
    b = RANDOM_BITS
    available = 2**b / (b * log2) - arb("1.25506") * 2 ** (b - 1) / ((b - 1) * log2)
    assert available > 2**175 and SIDE**2 * 2**20 * 2**129 <= 2**175
    b = 192
    wide = 2**b / (b * log2) - arb("1.25506") * 2 ** (b - 1) / ((b - 1) * log2)
    assert wide > 2**183 and 2 * (cut + 2) * 2**20 * 2**134 < 2**183
    early_bits = 2 * cut + 7
    tau_bits = (early_bits + 19) // 20 + 5 * small
    # At most six times tau representations per index, then grant losing half
    # to modular reduction, and up to eight terms per sparse section product.
    required = STRIPPED - tau_bits - 7
    assert 6 * 2 * 8 < 2**7 and required == 149_076_631
    mixed = cut - 2 * tau_bits - 42
    assert 12**2 * 64 * (cut + 2) < 2**42 and mixed == 132_056_829
    print("Log2 least k, upper bound on log2(n-1)", minimum, maximum)
    print(
        "Divisor bits, coefficient difference bits, log2 prime count lower bound",
        divisor_bits,
        coefficient_bits,
        available.log() / log2,
    )
    print(
        "Early divisor bits, log2 dyadic and mixed lower bounds",
        tau_bits,
        required,
        mixed,
    )


def norm_sum(length):
    """One real-coordinate contribution per normalized Eisenstein generator."""
    result = np.zeros(length, dtype=np.int64)
    limit = 6 * (length - 1) + 1
    for x in range(1, isqrt(limit) + 1):
        if x % 3 == 0:
            continue
        y = np.arange((x + 1) % 2, isqrt((limit - x * x) // 3) + 1, 2, dtype=np.int64)
        if not len(y):
            continue
        positions = (x * x + 3 * y * y - 1) // 6
        weight = x if x % 3 == 1 else -x
        result[positions] += 2 * weight
        if y[0] == 0:
            result[positions[0]] -= weight
    return result


def exact_controls():
    length = 2**18 + 1
    first = euler(1, length)
    pair = first.mul_low(first, length)
    fourth = pair.mul_low(pair, length)
    values = norm_sum(length)
    assert all(int(fourth[i]) == int(v) for i, v in enumerate(values))
    hits = set(np.flatnonzero(values == 2).tolist())
    direct = {
        2 * t * t
        for t in range(1, isqrt((length - 1) // 2) + 1)
        if fmpz(12 * t * t + 1).is_prime()
    }
    assert hits == direct and not np.any(values == -2)
    print(
        "Positive indices, coefficient-2 primes, passes mod 13 and 101",
        length - 1,
        len(hits),
        *(int(np.sum(values % p == 2)) for p in (13, 101)),
    )
    return values


def sections(h, threes):
    """Compute only [q^(H*w)] E(q)^4 for w=0,...,2H by matching residues."""
    pentagonal = [[] for _ in range(h)]
    for m in range(1 - 2 * h, 2 * h):
        p = m * (3 * m - 1) // 2
        if p <= 2 * h * h:
            pentagonal[p % h].append((p, 1 - 2 * (m % 2), m))
    assert max(map(len, pentagonal)) <= 4
    matched = [0] * (2 * h + 1)
    selected = [0] * (2 * h + 1)
    contribution = [0] * h
    triangular = [0] * h
    for j in range(2 * h):
        tri = j * (j + 1) // 2
        r = -tri % h
        triangular[r] += 1
        for p, sign, m in pentagonal[r]:
            w = (p + tri) // h
            if w <= 2 * h:
                matched[w] += sign * (1 - 2 * (j % 2)) * (2 * j + 1)
                contribution[r] += 1
                if j < h and -h <= m < h and m % 2 == 0:
                    selected[w] += 1
    assert sum(selected) == h
    assert sum(v * v for v in triangular) <= 4 * h * (1 + threes)
    assert all(c <= 4 * v for c, v in zip(contribution, triangular))
    if not threes:
        assert max(contribution) <= 8 and set(triangular) == {2}
    assert all(matched[w] for w, freq in enumerate(selected) if freq)
    return matched, selected, contribution


def section_controls(values):
    for twos, threes in (
        (3, 0),
        (5, 0),
        (8, 0),
        (15, 0),
        (0, 5),
        (0, 9),
        (4, 2),
        (7, 5),
    ):
        h = 2**twos * 3**threes
        terms, chosen, contributions = sections(h, threes)
        for w, value in enumerate(terms):
            if h * w < len(values):
                assert value == values[h * w]
        occupied = sum(bool(v) for v in terms)
        # The sum of the largest supports must cover the whole output.
        total = 0
        for size, c in enumerate(sorted(contributions, reverse=True), 1):
            total += c
            if total >= occupied:
                break
        assert total >= occupied
        print(
            "H, chosen support, full support, minimum from sorted contributions",
            h,
            sum(bool(v) for v in chosen),
            occupied,
            size,
        )


def smooth_controls():
    count = primes = 0
    for a in range(6, 31, 4):
        for b in range(5, 22, 4):
            n = (3**b << a) + 1
            if n.bit_length() > 39:
                continue
            k = (n - 1) // 6
            # A short independent norm walk on the requested smooth index.
            value = 0
            for y in range(0, isqrt(n // 3) + 1, 2):
                residual = n - 3 * y * y
                x = isqrt(residual)
                if x * x == residual:
                    value += (1 if y == 0 else 2) * (x if x % 3 == 1 else -x)
            assert k == (3 ** (b - 1) << (a - 1))
            z = pow(5, k, n)
            prime = bool(fmpz(n).is_prime())
            assert (value == 2) == prime == ((z * z - z + 1) % n == 0)
            count += 1
            primes += prime
    print("Smooth labels, primes", count, primes)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 128
    start = process_time()
    bounds()
    values = exact_controls()
    section_controls(values)
    smooth_controls()
    print("CPU seconds", process_time() - start)
