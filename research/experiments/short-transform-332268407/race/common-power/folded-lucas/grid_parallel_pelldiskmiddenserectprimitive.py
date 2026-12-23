"""Primitive parity, square dilations and tagging by two axes of zero sections."""

from math import ceil, expm1, gcd, isqrt, log, log1p, prod
from random import Random
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_parallel_pelldiskmiddenserectangle import SIDE, A, B
from grid_parallel_pelldiskmiddenserectpack import (
    ADDRESS,
    CHECK_BITS,
    LOW_BITS,
    WEIGHT,
    decode,
    element,
    integer,
    packed,
)


def theta(limit):
    """Multiply Euler parity by the positive-square series at q²."""
    series = np.zeros(limit + 1, dtype=np.uint8)
    m = np.arange(-isqrt(limit), isqrt(limit) + 1, dtype=np.int64)
    powers = m * (3 * m + 1) // 2
    powers = powers[powers <= limit]
    for y in range(1, isqrt(limit // 2) + 1):
        pos = powers + 2 * y * y
        series[pos[pos <= limit]] ^= 1
    return series


def primitive(raw):
    """Apply the inverse square operator by repeated Frobenius in the dilation algebra."""
    limit = 24 * len(raw) - 23
    power = 2
    result = raw
    work = []
    while 7**power <= limit:
        previous = result
        result = previous.copy()
        touched = 0
        d = 7
        while d**power <= limit:
            if gcd(d, 30) == 1:
                step = d**power
                offset = (step - 1) // 24
                view = result[offset::step]
                view ^= previous[: len(view)]
                touched += len(view)
            d += 2
        work.append(touched)
        power *= 2
    return result, work


def direct_pairs(limit):
    """Independent primitive lattice count in positive coordinates."""
    values = np.zeros(limit + 1, dtype=np.uint8)
    for x in range(1, isqrt(24 * limit + 1) + 1, 2):
        if x % 3 == 0:
            continue
        x_index = (x * x - 1) // 24
        y = np.arange(1, isqrt((limit - x_index) // 2) + 1, dtype=np.int64)
        y = y[np.gcd(x, y) == 1]
        values[x_index + 2 * y * y] ^= 1
    return values


def shifted(word, bit, multiplier):
    """Apply an address-bit change to a sum of untruncated tags."""
    parity, one, three, five, checksum = word
    b = element(ADDRESS, 1 << bit)
    return (
        parity,
        one + b * parity,
        three + b * one**2 + b**2 * one + b**3 * parity,
        five + b * one**4 + b**4 * one + b**5 * parity,
        checksum * multiplier,
    )


def project(word):
    parity, one, three, five, checksum = word
    return (
        parity
        | (integer(one) << 1)
        | (integer(three) << 33)
        | (integer(five) << 65)
        | ((integer(checksum) & ((1 << CHECK_BITS) - 1)) << LOW_BITS)
    )


def read(series, index, width, height, rho):
    """Fold from the upper corner, shrinking the required series at each step."""
    assert all(d > 0 and d & (d - 1) == 0 for d in (width, height))
    assert index * 16 ** (width - 1) * 81 ** (height - 1) < len(series)
    unit = (1, ADDRESS.zero(), ADDRESS.zero(), ADDRESS.zero(), WEIGHT.one())
    empty = (0, ADDRESS.zero(), ADDRESS.zero(), ADDRESS.zero(), WEIGHT.zero())
    steps = []
    for radix, extent, base in ((16, width, 0), (81, height, 13)):
        for bit in range(extent.bit_length() - 1):
            steps.append((radix ** (1 << bit), base + bit))
    steps.sort(reverse=True)
    # For small panels a short integer encodes each word as a subset of tags.
    # Distinct words are updated only once per step.
    ids = series[: index * prod(r for r, _ in steps) + 1]
    assert width * height <= 16
    table = [empty, unit]
    for radix, bit in steps:
        size = (len(ids) - 1) // radix + 1
        count = len(table)
        assert count <= 256
        multiplier = rho ** (1 << bit)
        ids = ids[:size].astype(np.uint16) + count * ids[::radix].astype(np.uint16)
        combined = [None] * (count * count)
        for code in np.unique(ids):
            hi, lo = divmod(int(code), count)
            left = table[lo]
            right = shifted(table[hi], bit, multiplier)
            combined[code] = (
                left[0] ^ right[0],
                *(a + b for a, b in zip(left[1:], right[1:])),
            )
        table = combined
    return project(table[ids[index]])


def check_grid(series, rho):
    checked = total = marked = 0
    queries = []
    for a in range(4, 26, 2):
        for b in range(3, 16, 2):
            if (a // 2 + b // 2) % 2 == 0:
                continue
            start = 2 ** (a - 3) * 3 ** (b - 1)
            for width in (1, 2, 4):
                for height in (1, 2, 4):
                    if start * 16 ** (width - 1) * 81 ** (height - 1) >= len(series):
                        continue
                    queries.append((start, width, height))
    timer = process_time()
    results = [read(series, *case, rho) for case in queries]
    fold_time = process_time() - timer
    timer = process_time()
    expected = []
    for start, width, height in queries:
        expected.append(
            [
                i + SIDE * j
                for j in range(height)
                for i in range(width)
                if fmpz(1 + 24 * start * 16**i * 81**j).is_prime()
            ]
        )
    prime_time = process_time() - timer
    for (start, width, height), word, hits in zip(queries, results, expected):
        assert word == packed(hits, rho)
        assert decode(word, rho) == (hits if len(hits) <= 3 else None)
        for address in hits:
            j, i = divmod(address, SIDE)
            n = 1 + 24 * start * 16**i * 81**j
            proof = pow(5, (n - 1) // 6, n)
            assert (proof**2 - proof + 1) % n == 0
        checked += 1
        total += width * height
        marked += len(hits)
    assert (checked, total, marked) == (49, 104, 22)
    print(
        "Panels, labels with repeats, primes with repeats, fold and FLINT ms",
        checked,
        total,
        marked,
        1000 * fold_time,
        1000 * prime_time,
    )


def fold_checks(rho):
    """Test each of the 26 tag transformations on sparse sums across the full grid."""
    rng = Random(819281)
    count = 0
    for bit in range(26):
        for size in range(9):
            subset = [rng.randrange(SIDE**2) & ~(1 << bit) for _ in range(size)]
            tags = [element(ADDRESS, v) for v in subset]
            word = (
                size % 2,
                *(sum((x**power for x in tags), ADDRESS.zero()) for power in (1, 3, 5)),
                sum((rho**v for v in subset), WEIGHT.zero()),
            )
            offset = 1 << bit
            assert project(shifted(word, bit, rho**offset)) == packed(
                [v + offset for v in subset], rho
            )
            count += 1
    print("Full-width tag shifts", count)


def locate(rho, query, prove):
    """Try one short list, then follow a nonzero child down to two positions."""
    first, size = 0, SIDE**2
    word = query(first, size)
    if not word:
        return None
    proposal = decode(word, rho)
    if proposal and prove(proposal[0]):
        return proposal[0]
    while size > 2:
        size //= 2
        left = query(first, size)
        if left:
            word = left
        else:
            first += size
    hits = decode(word, rho)
    assert hits and first <= hits[0] < first + size
    assert prove(hits[0])
    return hits[0]


def branch_checks(rho):
    rng = Random(241116)
    panels = [rng.sample(range(SIDE**2), size) for size in range(65)]
    # At a degenerate seed the eight-point set has zero total tag. Removing
    # address 11 makes the short decoder propose exactly that missing point.
    zero = WEIGHT.zero()
    collision = list(range(8, 16))
    assert packed(collision, zero) == 0
    collision.remove(11)
    assert decode(packed(collision, zero), zero) == [11]
    panels.append(collision)
    long_runs = 0
    for hits in panels:
        seed = zero if hits is collision else rho
        reads = []

        def query(first, size, values=hits, key=seed, observed=reads):
            assert first % size == 0 and size & (size - 1) == 0
            observed.append((first, size))
            return packed([x for x in values if first <= x < first + size], key)

        found = locate(seed, query, hits.__contains__)
        assert (found in hits) if hits else (found is None)
        assert len(reads) == (1 if len(hits) <= 3 else 26)
        long_runs += len(reads) > 1
    print(
        "Planted panels, descents including a spurious singleton",
        len(panels),
        long_runs,
    )


def raw_at(n):
    """Compute an isolated Euler/square coefficient by exact square checks."""
    assert n % 24 == 1
    count = 0
    for y in range(1, isqrt(n // 48) + 1):
        value = n - 48 * y * y
        if isqrt(value) ** 2 == value:
            count += 1
    return count


def alias_checks():
    n = 2**10 * 3**13 + 1
    prime = n // 49
    assert n == 49 * prime and fmpz(prime).is_prime()
    assert raw_at(n) == 3 and raw_at(prime) == 1
    print(
        "Raw, corrected at smooth alias", raw_at(n) % 2, (raw_at(n) + raw_at(prime)) % 2
    )
    for q in (7, 13, 19, 31):
        for depth in (1, 2, 3):
            exponent = 2**depth
            n = 73 * q**exponent
            # The only possible scaling integers d with d²|n are powers of q.
            counts = [1 + j for j in range(exponent + 1)]
            if n < 2**32:
                assert raw_at(n) == counts[-1]
            trace = [counts[-1] % 2]
            for layer in range(1, depth + 1):
                step = 2**layer
                counts = [sum(counts[j::-step]) % 2 for j in range(exponent + 1)]
                trace.append(counts[-1])
            assert trace == [1] * depth + [0]
    print("Forced correction cases", 12)
    for p in (16777633, 16777777):
        assert fmpz(p).is_prime() and p % 24 == 1 and p > 2**24
    witness_count = 0
    for q in range(2**24 + 1000, 2**24 + 5000):
        if not fmpz(q).is_prime():
            continue
        p = 16777633 if q * q % 5 == 1 else 16777777
        assert p * q * q % 120 == 73 and p != q
        witness_count += 1
    assert witness_count == 252
    print("Distinct required square dilations in test interval", witness_count)


def estimate():
    limit = 1 << 24
    flag = np.ones(limit + 1, dtype=bool)
    flag[:2] = False
    for p in range(2, isqrt(limit) + 1):
        if flag[p]:
            flag[p * p :: p] = False
    primes = np.flatnonzero(flag)
    assert len(primes) == 1_077_871
    early = 1 / np.prod(1 - 1 / primes[primes <= 1 << 17])
    late = 1 / np.prod(1 - 1 / primes)
    expected = 9_165_959 * early / late
    actual = 6_494_721
    mid = (A + 2 * (SIDE - 1)) * log(2) + (B + 2 * (SIDE - 1)) * log(3)
    rate = late / mid
    print(
        "Cutoff, multiplier, expected survivors, relative deviation",
        limit,
        late,
        expected,
        actual / expected - 1,
    )
    print(
        "Expected hits, model chance, 20% lower rate, 50% count",
        actual * rate,
        -expm1(actual * log1p(-rate)),
        -expm1(actual * log1p(-0.8 * rate)),
        ceil(log(0.5) / log1p(-rate)),
    )
    assert SIDE**2 - actual == 60_614_143


def bounds():
    log3 = arb(3).log() / arb(2).log()
    gap = 4 * (SIDE - 1) * (1 + log3)
    lo = A + B * log3
    hi = lo + gap
    assert gap < 84694 and lo > 332192812 and hi < 332277507
    assert 2**27 * arb(7).log() / arb(2).log() > 332277508
    assert 24 * 2**24 > 332277508
    assert gap < lo / 2
    lo_index = A - 3 + (B - 1) * log3
    assert 332192808 < lo_index < 332192809
    assert 332277501 < lo_index + gap < 332277502
    assert 25 + 2 * 166096393 < lo and 166096393 * arb(2).log() < 2**27
    print("Index logs, difference", lo_index, lo_index + gap, gap)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    ctx.prec = 128
    bounds()
    limit = 18 * 16**3 * 81
    start = process_time()
    raw = theta(limit)
    middle = process_time()
    exact, work = primitive(raw)
    end = process_time()
    print(
        "Max index, raw and primitive CPU ms, touched",
        limit,
        1000 * (middle - start),
        1000 * (end - middle),
        work,
    )
    reduced = 2**18
    reference = direct_pairs(reduced)
    k = np.arange(reduced + 1, dtype=np.int64)
    eligible = (24 * k + 1) % 5 != 0
    assert np.array_equal(exact[: reduced + 1][eligible], reference[eligible])
    assert (
        eligible.sum() == 209716
        and np.count_nonzero((raw[: reduced + 1] ^ reference)[eligible]) == 4289
    )
    print(
        "Direct primitive comparisons, changes",
        eligible.sum(),
        np.count_nonzero((raw[: reduced + 1] ^ reference)[eligible]),
    )
    rng = Random(818116)
    rho = element(WEIGHT, rng.getrandbits(256))
    check_grid(exact, rho)
    fold_checks(rho)
    branch_checks(rho)
    alias_checks()
    estimate()
