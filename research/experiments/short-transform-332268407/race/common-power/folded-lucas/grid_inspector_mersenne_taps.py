"""Replay inverse-theta tap parity checks and short.csv zero certificates."""

import resource
from collections import Counter
from math import gcd, isqrt

import numpy as np
from flint import ctx, fmpz

from grid_inspector_effort import refreshed
from grid_inspector_mersenne_bins import inverse_table


def check_reduced(max_p=19):
    """Count all strictly ordered divisor pairs and both kinds of positive norms."""
    max_h = 3 * ((1 << max_p) - 1)
    pairs = np.zeros(max_h + 1, dtype=np.uint8)
    for x in range(1, isqrt(max_h) + 1):
        pairs[x * (x + 1) :: x] ^= 1
    squares = np.arange(1, isqrt(max_h) + 1) ** 2
    for coeff, residue in ((12, 13), (4, 5)):
        norms = np.zeros_like(pairs)
        for y in range(1, isqrt(max_h // coeff) + 1):
            term = coeff * y * y
            norms[squares[: isqrt(max_h - term)] + term] ^= 1
        assert np.array_equal(norms[residue::24], pairs[residue::24])
        print("norm residue, checks", residue, len(pairs[residue::24]))

    table = inverse_table(1 << (max_p - 3))
    taps = ones = 0
    for p in range(3, max_p + 1, 2):
        mersenne = (1 << p) - 1
        r = (p - 3) // 2
        for j in range(r + 1):
            for e in (1, 2):
                idx = 4**r - 1 - e * ((4**j - 1) // 3)
                step = 8 * e * 4**j
                total = 0
                for z in range(1, isqrt((3 * mersenne - 1) // step) + 1):
                    if gcd(z, 6) == 1:
                        total ^= int(pairs[3 * mersenne - step * z * z])
                assert total == int(table[idx]), (p, j, e)
                taps += 1
                ones += total
    print("inverse entries checked, ones", taps, ones)


def admissible(e, d):
    last = isqrt((3 * 4**d - 1) // e)
    return [z for z in range(1, last + 1) if gcd(z, 6) == 1]


def witness(p, e, d, z, primes):
    multiplier = 3 * 4**d - e * z * z

    def residue(m):
        return (multiplier * pow(2, p - 2 * d, m) - 3) % m

    for q in primes:
        if residue(q) or not residue(q * q):
            continue
        for t in primes:
            if t > 97:
                break
            if pow(q * residue(t), (t - 1) // 2, t) == t - 1:
                return q, t
    return None


def zero_prefix(p, e, primes):
    """Return completed levels starting at j=r. Stop at the first missing witness."""
    levels = []
    for d in range(9):
        level = {}
        for z in admissible(e, d):
            pair = witness(p, e, d, z, primes)
            if pair is None:
                return levels
            level[z] = pair
        levels.append(level)
    return levels


def verify(p, e, levels):
    """Check the original H expression and certify nonsquares by square tables."""
    r = (p - 3) // 2
    assert fmpz(p).is_prime() and p == 2 * r + 3
    for d, level in enumerate(levels):
        j = r - d
        assert j >= 0
        possible = {
            z
            for z in range(1, 2 ** (d + 1))
            if z % 6 in (1, 5) and e * z * z < 3 * 4**d
        }
        assert set(level) == possible
        for z, (q, t) in level.items():
            assert fmpz(q).is_prime() and fmpz(t).is_prime() and q != t
            modulus = q * q * t
            h = (
                3 * (pow(2, p, modulus) - 1) - 8 * e * pow(4, j, modulus) * z * z
            ) % modulus
            assert h % q == 0 and h % (q * q) != 0
            assert (h // q) % t not in {x * x % t for x in range(t)}


def main():
    resource.setrlimit(resource.RLIMIT_CPU, (4, 5))
    ctx.threads = 1
    check_reduced()
    primes = [q for q in range(5, 2001) if fmpz(q).is_prime()]
    rows = refreshed("short.csv").decode().splitlines()[1:1601]
    sample = [int(line.split(",")[0]) for line in rows]
    selected = {332237683, 332268407, 332383277, 332266799}
    assert len(set(sample)) == 1600 and selected <= set(sample)
    for e in (1, 2):
        counts = Counter()
        for p in sample + [332192831]:
            levels = zero_prefix(p, e, primes)
            verify(p, e, levels)
            if p != 332192831:
                counts[len(levels)] += 1
            if p in selected or p == 332192831:
                print(
                    "p, e, zeros, witnesses", p, e, len(levels), sum(map(len, levels))
                )
        print("scale, prefix counts", e, sorted(counts.items()))


if __name__ == "__main__":
    main()
