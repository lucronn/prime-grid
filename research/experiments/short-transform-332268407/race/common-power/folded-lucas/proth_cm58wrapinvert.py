"""Invert complete rational rows using the increasing odd residue moduli."""

from collections import Counter
from hashlib import sha256
from math import gcd, isqrt, lcm
from time import process_time

import numpy as np
from flint import ctx, fmpz

from proth_cm58wraprows import FIRST, ONE, SIZE, U, X, components, row_bit
from proth_cm58wraprows_check import verify_identity

LAST = FIRST + 6 * (SIZE - 1)
DEPTH = 40
K = 10_150_418_274_571_575
EXAMPLES = (
    (11_496_699, 48_864_960, 50),
    (47_268_722, 47_820_377, 49),
    (1_922_474, 62_076_260, 54),
)


def square(i):
    return (FIRST + 6 * i)**2


def build(stop):
    """Tabulate by s squared rather than i, retaining the individual rows."""
    rows = []
    base = ONE
    for r in range(1, stop + 1):
        if r > 1:
            base *= ONE + X**r
        terms = list(components(r, base * (ONE + X**r) * (ONE + X**(r + 3))))
        verify_identity(r, terms)
        table = []
        for d, period, word in terms:
            q = d // gcd(29, d)
            scale = 29 * pow(2, 2 * U - 1, 2 * period) % (2 * period)
            values = bytes(row_bit(r, scale * y % (2 * period), period, word) for y in range(q))
            table.append((q, values))
        rows.append(table)
    return rows


def evaluate(row, y):
    return sum(values[y % q] for q, values in row) & 1


def signature(rows, i):
    return bytes(evaluate(row, square(i)) for row in rows)


def decode(rows, target):
    """All matching indices, including any collisions; no sieve assumptions."""
    if not DEPTH <= len(target) <= len(rows):
        raise ValueError("Need at least forty observed rows and a table covering them")
    modulus = 3
    live = [1]
    work = peak = 0
    for row, bit in zip(rows[:DEPTH], target):
        for q, _ in row:
            if modulus % q:
                new = lcm(modulus, q)
                squares = {z * z % q for z in range(q)}
                live = [y for a in live for y in range(a, new, modulus) if y % q in squares]
                modulus = new
        peak = max(peak, len(live))
        work += len(live)
        live = [y for y in live if evaluate(row, y) == bit]
    assert modulus == K and LAST**2 < 16 * K
    inverse = pow(K, -1, 8)
    result = []
    for y in live:
        z = y + (((1 - y) * inverse) % 8) * K
        for exact in (z, z + 8 * K):
            if exact > LAST**2:
                continue
            s = isqrt(exact)
            if s * s != exact or s < FIRST or (s - FIRST) % 6:
                continue
            if all(evaluate(row, exact) == bit for row, bit in zip(rows[DEPTH:], target[DEPTH:])):
                result.append((s - FIRST) // 6)
    return sorted(result), work, peak, len(live)


def shared_residue():
    """All pairs sharing s squared modulo K have a prescribed difference of squares."""
    gap = 2 * K // 3
    divisors = [1]
    for p, e in fmpz(gap).factor():
        divisors += [d * int(p)**j for d in divisors for j in range(1, e + 1)]
    for distance in divisors:
        middle = gap // distance
        low, rem = divmod(middle - FIRST - 3 * distance, 6)
        high = low + distance
        if rem == 0 and 0 <= low < high < SIZE:
            assert square(high) - square(low) == 8 * K
            yield low, high


def collisions(rows):
    counts = Counter()
    for a, b in shared_residue():
        left = signature(rows, a)
        right = signature(rows, b)
        n = next(k for k, (x, y) in enumerate(zip(left, right)) if x != y)
        counts[n] += 1
    assert sum(counts.values()) == 196 and max(counts) == 50
    print("identical square residue, first differing row minus one", sorted(counts.items()))
    for a, b, shared in EXAMPLES:
        left, right = signature(rows, a), signature(rows, b)
        assert left[:shared] == right[:shared] and left[shared] != right[shared]
        pair, work, peak, final = decode(rows, left[:DEPTH])
        assert pair == [a, b]
        assert decode(rows, left[:shared])[0] == [a, b]
        assert decode(rows, left[:shared + 1])[0] == [a]
        assert decode(rows, right[:shared + 1])[0] == [b]
        print("pair, shared, work, peak, final", pair, shared, work, peak, final)
        print("word", "".join(map(str, left[:shared])))


def independent(rows):
    """Recompute representative indices and sum their coefficients literally."""
    base = ONE
    checked = 0
    for r, row in enumerate(rows, 1):
        if r > 1:
            base *= ONE + X**r
        terms = list(components(r, base * (ONE + X**r) * (ONE + X**(r + 3))))
        for a, b, _ in EXAMPLES:
            for i in (a, b):
                total = 0
                for _, width, word in terms:
                    n = (1 + 58 * pow(4, U, 8 * width) * square(i)) % (8 * width)
                    n += 8 * width * (r // (8 * width) + 2)
                    start = r // 4 + 1
                    stop = (n - 1) // 4
                    for m in range(start, stop):
                        t = m * n - 1 - r * (stop + 1 - m) - r * (r + 1) // 2
                        total ^= (word >> (t % width)) & 1
                assert total == evaluate(row, square(i))
                checked += 1
    print("literal row checks", checked)


def trial():
    """Check the six labels by direct modular powers at every odd prime through 2^25."""
    limit = 1 << 25
    sieve = np.ones(limit // 2, dtype=np.bool_)
    sieve[0] = False
    for j in range(1, isqrt(limit) // 2 + 1):
        if sieve[j]:
            p = 2 * j + 1
            sieve[p * p // 2::p] = False
    labels = [i for a, b, _ in EXAMPLES for i in (a, b)]
    hits = {i: [] for i in labels}
    count = 0
    for offset in range(0, len(sieve), 1 << 19):
        p = 2 * (offset + np.flatnonzero(sieve[offset:offset + (1 << 19)])) + 1
        count += len(p)
        power = np.ones_like(p)
        for bit in bin(2 * U + 1)[2:]:
            power = power * power * (1 + int(bit)) % p
        scale = 29 * power % p
        for i in labels:
            hits[i].extend(p[(1 + scale * (square(i) % p)) % p == 0].tolist())
    for i, factors in hits.items():
        for p in factors:
            assert fmpz(p).is_prime()
            assert (1 + 58 * square(i) * pow(4, U, p)) % p == 0
    assert [i for i in labels if hits[i]] == [1_922_474]
    assert hits[1_922_474][:2] == [101, 773]
    print("odd primes, factors", count, hits)


def sample(rows):
    labels = [0, SIZE - 1]
    for j in range(62):
        digest = sha256(f"row inverse {j}".encode("ascii")).digest()
        labels.append(int.from_bytes(digest[:4], "little") % SIZE)
    assert len(set(labels)) == len(labels)
    stats = []
    extra = []
    start = process_time()
    for i in labels:
        result, work, peak, final = decode(rows, signature(rows[:DEPTH], i))
        assert i in result
        if len(result) > 1:
            extra.append(result)
        stats.append((len(result), work, peak, final))
    elapsed = process_time() - start
    print("sample multiplicities", sorted(Counter(x[0] for x in stats).items()))
    for a, b in extra:
        left = signature(rows, a)
        right = signature(rows, b)
        first = next(r for r, (x, y) in enumerate(zip(left, right), 1) if x != y)
        print("sample collision, first differing row", a, b, first)
    _, work, peak, final = zip(*stats)
    print("work, peak, final min/max", [(min(x), max(x)) for x in (work, peak, final)])
    print("sample CPU", elapsed)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    tables = build(55)
    collisions(tables)
    independent(tables)
    trial()
    sample(tables)
    print("CPU", process_time() - start)
