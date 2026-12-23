"""Check short Gaussian orbit traces on small prime and composite labels."""

from math import comb, gcd
from time import process_time

from flint import ctx, fmpz


def label(p):
    sign = 1 if p % 8 in (1, 7) else -1
    return 2**p - sign * 2 ** ((p + 1) // 2) + 1


def transfer_rows(limit, n):
    """Coefficients of 2*T_j(1-2X), via the Chebyshev recurrence."""
    rows = [[2], [2, -4]]
    for j in range(2, limit + 1):
        row = [0] * (j + 1)
        for i, value in enumerate(rows[-1]):
            row[i] += 2 * value
            row[i + 1] -= 4 * value
        for i, value in enumerate(rows[-2]):
            row[i] -= value
        rows.append([value % n for value in row])
    return rows


def advance(rows, values, steps, n):
    """Apply the dual trace operator to an arbitrary vector of moments."""
    for _ in range(steps):
        values = [
            sum(a * x for a, x in zip(row, values)) % n for row in rows
        ]
    return values


def predictions(limit, n, p):
    correction = []
    moments = []
    beta = 1
    for j in range(limit + 1):
        if j:
            beta = beta * (4 * j - 3) * pow(4 * j - 1, -1, n) % n
        arcsine = comb(2 * j, j) * pow(4, -j, n) % n
        correction.append((2**p - 1) * beta % n)
        moments.append((arcsine + correction[-1]) * pow(8, -1, n) % n)
    return correction, moments


def projective_seeds(p, n):
    """Evaluate F^(p-1) on each residue using homogeneous coordinates."""
    seeds = []
    for u in range(n):
        x, z = u, 1
        for _ in range(p - 1):
            x, z = (x - z)**2 % n, -4 * x * z % n
        if x == 0 and gcd(z, n) == 1:
            seeds.append(u)
    return seeds


def direct_checks(p, n, prime, expected):
    seeds = projective_seeds(p, n)
    if prime:
        k = (n - 1) // 4
        by_characters = [
            u for u in range(n)
            if pow(u, k, n) == n - 1 and pow(1 - u, 2 * k, n) == n - 1
        ]
        assert seeds == by_characters and len(seeds) == 2 ** (p - 3)
        assert len(expected) <= k
        for j, value in enumerate(expected):
            assert sum(pow(u, j, n) for u in seeds) % n == value
            raw = (-1)**j * (comb(2 * k, j) - comb(2 * k, k - j))
            assert raw % n == 8 * value % n
    else:
        assert p == 13 and n == 8321 and not seeds
    print("Exhaustive seeds", p, n, len(seeds))


def run():
    counts = {True: 0, False: 0}
    screened = {True: 0, False: 0}
    for p in (5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41):
        assert fmpz(p).is_prime()
        n = label(p)
        prime = bool(fmpz(n).is_prime())
        survives = all(n % (4 * step * p + 1) for step in (1, 2))
        limit = 3 * p if survives else p
        rows = transfer_rows(limit, n)
        correction, expected = predictions(limit, n, p)
        seeds = [(-1)**j for j in range(limit + 1)]
        assert advance(rows, seeds, p - 3, n) == expected
        for x in (0, 1, -3):
            initial = [pow(x, j, n) for j in range(limit + 1)]
            actual = advance(rows, initial, p, n)
            assert actual == [(a + b) % n for a, b in zip(initial, correction)]
        if p <= 13:
            direct_checks(p, n, prime, expected)
        counts[prime] += limit
        if survives:
            screened[prime] += 1
    assert counts == {True: 203, False: 426}
    assert screened == {True: 4, False: 4}
    print("Positive-degree moments by primality", counts)
    print("Labels passing both initial strips by primality", screened)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    run()
    print("CPU seconds", process_time() - start)
