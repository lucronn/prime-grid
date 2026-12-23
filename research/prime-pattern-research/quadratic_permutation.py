"""Signed permutation support on exact odd four-square shells."""

from collections import Counter, defaultdict
from math import gcd

from quadratic_cube import bilinear, shell_points
from quadratic_single_bounds import M, N, U_BITS, V_BITS


def signed_one(a):
    return a if a % 4 == 1 else -a


def cells(absolute):
    """One entry per normalized pair of sign-opposite cells with 16 dividing L."""
    even, = [a for a in absolute if a % 2 == 0]
    odd = [signed_one(a) for a in absolute if a % 2]
    assert even % 4 == 2
    signs = Counter(a % 8 for a in odd)
    if len(signs) == 1:
        return []
    x, = [a for a in odd if signs[a % 8] == 1]
    y, z = [a for a in odd if a != x]
    values = []
    for first, second in sorted({(y, z), (z, y)}):
        options = [first*(x-second)+e*(x+second) for e in (-even, even)]
        selected, = [v for v in options if v % 16 == 0]
        assert all(v % 8 == 0 for v in options)
        if selected:
            values.append(abs(selected))
    return values


def compare(n, counts):
    observed = defaultdict(Counter)
    for point in shell_points(n):
        orbit = observed[tuple(sorted(map(abs, point)))]
        z = bilinear(point)
        if z > 0 and z % 16 == 0:
            orbit[z] += 1
    for key, actual in observed.items():
        expected = Counter(cells(key))
        assert actual == Counter({z: 16*number for z, number in expected.items()})
        counts["orbits"] += 1
        counts["eligible cells"] += sum(expected.values())
        counts["same slope doubles"] += int(2 in expected.values())
        if n == 8191:
            viable = [z for z in expected.elements() if z % 64 == 0 and gcd(z, n) == 1]
            counts[f"8191 at K=64 with {len(viable)}"] += 1
    if n == 8191:
        for key, z, count in (((5, 55, 71, 10), 3520, 1),
                              ((3, 39, 81, 10), 2496, 2),
                              ((3, 15, 89, 6), 960, 1)):
            assert observed[tuple(sorted(key))][z] == 16*count


def residue_checks():
    tests = 0
    for k in (16, 32, 64, 128, 256):
        for ratio in range(1, k, 8):
            found = set()
            for x in range(5, k, 8):
                for e in range(2, k, 4):
                    # Divide both L cells by the square of the odd coordinate z.
                    if (ratio*(x-1)+e*(x+1)) % k or (x-ratio-e*(x+ratio)) % k:
                        continue
                    assert ((ratio+1)*(x*x-ratio)+x*(ratio-1)**2) % k == 0
                    found.add((x, e))
            assert len(found) <= 16
            tests += 1
    # Logarithmic exponents in the finite union bound.
    assert 65*9 < 2**10 and 4096*28+(N+53)//12+1 < 14_000_000
    assert N-M//2+14_000_000+73 == 124_731_020
    assert U_BITS+V_BITS-5-124_731_020 > 16_365_300
    print("Opposite sign residue checks", tests)


if __name__ == "__main__":
    results = Counter()
    for total in [*range(7, 512, 8), 8191]:
        compare(total, results)
    print("Absolute permutations", dict(results))
    residue_checks()
