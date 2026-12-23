"""Replay signed power comparisons on the 360-step Proth grid, offline."""

from math import expm1, gcd, isqrt, log, log1p, prod
from time import process_time

import numpy as np
from flint import ctx, fmpz

from grid_return_supply import BLOCKS, H, K, M, LAST, YEAR, primes_through, products


def auxiliary_primes():
    # r == 1 mod 8, r == 2 mod 3, and both r and 2r+1 must be prime.
    first = 2_660_000_000
    first += (17 - first) % 24
    length = 15_000_000
    flags = np.ones(length, dtype=bool)
    end = first + 24 * (length - 1)
    for p in primes_through(isqrt(2 * end + 1)):
        if p <= 3:
            continue
        for start, stride in ((first, 24), (2 * first + 1, 48)):
            index = -start * pow(stride, -1, p) % p
            flags[index::p] = False
    pair_primes = first + 24 * np.flatnonzero(flags)
    print("Prime pairs", len(pair_primes))
    for r in pair_primes.tolist():
        u = (r - 1) // 4
        if pow(2, u, r) != 1 or pow(2, u // 2, r) == 1:
            continue
        if pow(H, u, r) != r - 1:
            continue
        if any(pow(2, u // p, r) == 1 for p, _ in fmpz(u).factor() if p != 2):
            continue
        assert len({pow(c, u, r) for c in (1, 3, H, 3 * H)}) == 4
        yield 2 * r + 1


def outer_products(left, right, q):
    # Balanced operands keep every product strictly inside signed 64 bits.
    assert (q // 2)**2 < 2**63
    a = np.asarray(left, dtype=np.int64) % q
    b = np.asarray(right, dtype=np.int64) % q
    a[a > q // 2] -= q
    b[b > q // 2] -= q
    return np.multiply.outer(a, b).ravel() % q


def inverse_products(values, initial, q):
    result = [initial]
    for value in values:
        inverse = pow(value, -1, q)
        result.extend([inverse * x % q for x in result])
    return result


def matching_labels(primes):
    rows_a = np.array([a for a in products(BLOCKS[:9]) if a % 3 == 1], dtype=np.int64)
    rows_b = np.array(products(BLOCKS[9:13]), dtype=np.int64)
    # Enumerate products in the same bit order as inverse_products.
    left = BLOCKS[13:19]
    right = BLOCKS[19:]
    cols_a = products(left[::-1])
    cols_b = products(right[::-1])
    assert len(rows_a) * len(rows_b) == 6144
    assert len(cols_a) * len(cols_b) == 8192
    marked = np.empty(1 << 19, dtype=bool)
    for q in primes:
        row = outer_products(rows_a, rows_b, q)
        col = outer_products(inverse_products(left, 1, q),
                             inverse_products(right, -pow(2, -M, q) % q, q), q)
        # Matching the low 19 bits only makes a shortlist. Compare all
        # full residues before enumerating every matching pair of positions.
        lo_row = row & (len(marked) - 1)
        lo_col = col & (len(marked) - 1)
        marked.fill(False)
        marked[lo_row] = True
        some_cols = col[marked[lo_col]]
        marked.fill(False)
        marked[lo_col] = True
        some_rows = row[marked[lo_row]]
        for value in np.intersect1d(some_rows, some_cols):
            for i in np.flatnonzero(row == value).tolist():
                a, b = divmod(i, len(rows_b))
                x = int(rows_a[a]) * int(rows_b[b])
                for j in np.flatnonzero(col == value).tolist():
                    c, e = divmod(j, len(cols_b))
                    d = x * cols_a[c] * cols_b[e]
                    assert H % d == 0 and d % 3 == 1
                    assert (d * pow(2, M, q) + 1) % q == 0
                    yield d, q


def check_witness(d, q, trial):
    r = (q - 1) // 2
    u = (r - 1) // 4
    assert all(r % p and q % p for p in trial if p <= isqrt(q))
    assert fmpz(q).is_prime() and fmpz(r).is_prime()
    assert pow(3, r, q) == 1 and (d * pow(2, M, q) + 1) % q == 0
    # Independent verification of the exact order, using only trial primes.
    assert u % 2 == 0 and u // 2 > M + K and pow(2, u, r) == 1
    remaining = u
    for p in trial:
        if p * p > remaining:
            break
        if remaining % p == 0:
            assert pow(2, u // p, r) != 1
            while remaining % p == 0:
                remaining //= p
    if remaining > 1:
        assert pow(2, u // remaining, r) != 1
    assert len({pow(c, u, r) for c in (1, 3, H, 3 * H)}) == 4


def screened(matches, threshold):
    primorial = prod(primes_through(threshold))
    shift = pow(2, M, primorial)
    return [(d, q) for d, q in matches if gcd(shift * d + 1, primorial) == 1]


def search():
    start = process_time()
    primes = list(auxiliary_primes())
    matches = list(matching_labels(primes))
    trial = primes_through(isqrt(max(primes)))
    for d, q in matches:
        check_witness(d, q, trial)
    assert len(set(d for d, _ in matches)) == len(matches)
    print("Auxiliary primes, distinct matches", len(primes), len(matches))
    survivors = screened(matches, LAST)
    deep = screened(matches, 65536)
    for d, q in survivors:
        assert all((d * pow(2, M, p) + 1) % p for p in trial if p <= LAST)
    for d, q in deep:
        assert all((d * pow(2, M, p) + 1) % p for p in trial if p <= 65536)
    print("Through 4096, through 65536", len(survivors), len(deep))
    print("First deeper control", deep[0])
    print("All q after 4096", [q for _, q in survivors])
    assert (len(primes), len(matches), len(survivors), len(deep)) == (13081, 103, 29, 25)
    print("Minimum order over all matches", min((q - 3) // 8 for _, q in matches))
    print("CPU seconds", process_time() - start)
    return survivors


def original_control():
    d = 1934255625131953123
    s = 332966099
    r = 665932199
    assert H % d == 0 and d % 3 == 1
    assert all((d * pow(2, M, p) + 1) % p for p in range(2, LAST + 1))
    for q, order in ((5903, 2951), (6871, 6870), (1331864399, r)):
        assert (d * pow(2, M, q) + 1) % q == 0 and fmpz(q).is_prime()
        assert pow(3, order, q) == 1
        assert all(pow(3, order // int(p), q) != 1 for p, _ in fmpz(order).factor())
    assert 2951 % 13 == 6870 % 229 == H % 13 == 0
    assert H % 229 and pow(2, 76, 229) == 1 and pow(3, 76, 229) != 1
    assert pow(2, s, r) == 1 and fmpz(s).is_prime() and s > M + K
    assert r == 2 * s + 1 and H % r
    return d


def all_distinct(n, m, k):
    # Keep one representative of each pair of residues z and -z.
    sequence = [3]
    for _ in range(m - 4):
        sequence.append(sequence[-1]**2 % n)
    values = set()
    for i, x in enumerate(sequence):
        bases = [x]
        if i + k < len(sequence):
            bases.append(sequence[i + k] * pow(x, -1, n) % n)
        for b in bases:
            for exponent in (1, -1, 3, -3):
                z = pow(b, exponent, n)
                values.add(min(z, n - z))
    return len(values) == 4 * (2 * (m - 3) - k) and 1 not in values


def scaled_grid():
    k = 24
    h = 2**k - 1
    odd_blocks = (5, 7, 13, 17, 241)
    assert prod(odd_blocks) * 9 == h
    choices = [1]
    for q in odd_blocks:
        choices.extend([d * q for d in choices])
    threshold = prod(primes_through(257))
    totals = np.zeros((2, 3), dtype=int)
    seen = set()
    for m in range(29, 89):
        for d in choices:
            n = (d << m) + 1
            if n % 3 != 2:
                continue
            assert n not in seen
            seen.add(n)
            prime = bool(fmpz(n).is_prime())
            clear = all_distinct(n, m, k)
            assert not prime or clear
            assert prime == (pow(3, h << (m - 1), n) == n - 1)
            counts = [int(prime), int(not prime), int(clear and not prime)]
            totals[0] += counts
            if gcd(n, threshold) == 1:
                totals[1] += counts
    print("Primes, composites and mimics, all and through 257", totals.tolist())
    assert totals.tolist() == [[71, 889, 884], [71, 282, 282]]


def time_model(count):
    # An idealized screen in random order on the initial 4096-sieved grid.
    pool = 15_251_426
    rate = 1 / (M * log(2) * prod(1 - 1 / p for p in primes_through(LAST)))
    for seconds in (0.0052, 0.0066899223953):
        single = (M - 4) * seconds
        full = int(YEAR / single)
        assert full < count
        other_labels = (pool - count) * (full + 1) / (count + 1)
        bound = -expm1(other_labels * log1p(-rate))
        print("Seconds per step, days per control, controls per year, chance ceiling",
              seconds, single / 86400, full, bound)
    terms = 4 * (2 * (M - 3) - K)
    print("Residues and distinct pairs", terms, terms * (terms - 1) // 2)


if __name__ == "__main__":
    ctx.threads = 1
    pairs = search()
    assert original_control() not in {d for d, _ in pairs}
    scaled_grid()
    time_model(len(pairs) + 1)
