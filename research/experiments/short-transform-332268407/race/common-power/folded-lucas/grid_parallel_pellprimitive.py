"""Cubic endpoint and minimal primitive bases on the odd ternary positions."""

from itertools import combinations
from math import gcd

import gmpy2 as gmp
from flint import ctx, fmpz

from grid_parallel_pellseed import BASE, NONTRIVIAL, ONES, labels
from grid_parallel_pellternary import DEEP_LIMIT, S
from grid_strip_holdout import small_primes

PRIMITIVE = 7 * 13**3
CUBIC_7 = {3: 1, 5: 2, 9: 2, 11: 1}
CUBIC_91 = {3: 0, 5: 2, 9: 1, 11: 1}
CUBIC_5 = {1: 1, 2: 2, 3: 1, 4: 2}
CUBIC_41 = {1: 1, 5: 1, 9: 2, 13: 2}


def cubic_exponent(x, p):
    """Exponent of omega for the symbol of 1+x*sqrt(-3) at p."""
    if p % 3 == 1:
        roots = [z for z in range(p) if (z * z + z + 1) % p == 0]
        assert len(roots) == 2
        total = 0
        for z in roots:
            power = pow(1 + (1 + 2 * z) * x, (p - 1) // 3, p)
            total += [1, z, z * z % p].index(power)
        return total % 3

    # Inert p. Pairs are coefficients of 1 and sqrt(-3).
    a, b = 1, 0
    for _ in range((p * p - 1) // 3):
        a, b = (a - 3 * x * b) % p, (b + x * a) % p
    roots = [(1, 0), (p // 2, (p + 1) // 2), (p // 2, p // 2)]
    return roots.index((a, b))


def split_seed(j):
    if j % 4 == 1:
        return 41, CUBIC_41[j % 16]
    return 5, {3: 2, 7: 1}[j % 8]


def check_tables():
    assert S % 120 == 52
    assert pow(2, 12, 91) == pow(3, 6, 91) == 1
    for j in (3, 5, 9, 11):
        x = 4 * 3 ** ((j - 1) // 2) % 91
        a, b = cubic_exponent(x, 7), cubic_exponent(x, 13)
        assert gmp.jacobi(1 + 3 * x * x, 91) == -1
        assert a == CUBIC_7[j] and (a + b) % 3 == CUBIC_91[j]
        print("j mod 12, x mod 91, symbols at 7 and 13", j, x, a, b)
    for x in range(1, 5):
        assert cubic_exponent(x, 5) == CUBIC_5[x]
    for j in range(1, 16, 2):
        p, a = split_seed(j)
        assert pow(2, 60, p) == pow(3, 8, p) == 1
        x = (2**26 * 3 ** ((j - 1) // 2)) % p
        assert gmp.jacobi(1 + 3 * x * x, p) == -1
        assert cubic_exponent(x, p) == a
        print("j mod 16, split seed, x mod seed, exponent", j, p, x, a)


def reduced():
    tested = primes = split = split_primes = 0
    for s in range(28, 605, 24):
        for j, n in labels(s):
            if j % 2 == 0 or gcd(n, 455) != 1:
                continue
            x = (3 ** ((j - 1) // 2)) << (s // 2)
            assert n == 1 + 3 * x * x
            prime = bool(fmpz(int(n)).is_prime())
            tested += 1
            primes += prime
            a = CUBIC_91[j % 12]
            seeds = [
                (91, a),
                (PRIMITIVE, CUBIC_7[j % 12]),
                (BASE, (a + 2 * CUBIC_5[x % 5]) % 3),
            ]
            if s % 120 == 52:
                seeds.append(split_seed(j))
                split += 1
                split_primes += prime
            for seed, exponent in seeds:
                rhs = (-2, 1 + 3 * x, 1 - 3 * x)[exponent]
                y = gmp.powmod(seed, (n - 1) // 6, n)
                assert ((2 * y - rhs) % n == 0) == prime
                if prime:
                    assert y**3 % n == n - 1 and (y**2 % n != 1) == bool(exponent)
    assert (tested, primes, split, split_primes) == (1300, 29, 240, 6)
    print(
        "Reduced odd labels, primes, split labels, split primes",
        tested,
        primes,
        split,
        split_primes,
    )


def minimality():
    negative = list(range(1, 92))
    for s, j in ((52, 15), (52, 21), (76, 11), (124, 51)):
        n = (3**j << s) + 1
        assert fmpz(n).is_prime()
        negative = [g for g in negative if gmp.jacobi(g, n) == -1]
    assert negative == [91]

    controls = (
        (52, 15),
        (52, 21),
        (292, 47),
        (292, 99),
        (292, 129),
        (412, 51),
        (772, 159),
        (772, 191),
        (772, 209),
        (1012, 29),
    )
    singles = list(range(1, PRIMITIVE + 1))
    pairs = list(combinations(range(2, 42), 2))
    for s, j in controls:
        n = (3**j << s) + 1
        assert s % 120 == 52 and j % 2 and j <= s // 2
        assert gmp.powmod(split_seed(j)[0], (n - 1) // 2, n) == n - 1
        candidates = set(singles).union(range(2, 42))
        good = {
            g for g in candidates if gmp.jacobi(g, n) == -1 and gmp.powmod(g, (n - 1) // 3, n) != 1
        }
        singles = [g for g in singles if g in good]
        pairs = [(a, b) for a, b in pairs if a in good or b in good]
        print("s, j, remaining single bases and pairs", s, j, len(singles), len(pairs))
    assert singles == [PRIMITIVE]
    assert pairs == [(g, 41) for g in (5, 10, 15, 20, 30, 40)]


def position_305():
    """Check one production position with short arithmetic, conditional on primality."""
    j = 305
    extra = [p for p, _ in (*ONES, NONTRIVIAL)] + [1_990_657, 8_503_057]
    for p in (*small_primes(DEEP_LIMIT), *extra):
        assert (1 + pow(2, S, p) * pow(3, j, p)) % p
    negative = []
    for g in range(1, 41):
        odd = g
        while odd % 2 == 0:
            odd //= 2
        if gmp.jacobi(1 + pow(2, S, odd) * pow(3, j, odd), odd) == -1:
            negative.append(g)
    assert negative == [13, 26, 29, 31, 39]
    for p in (13, 29, 31):
        x = pow(2, S // 2, p) * pow(3, (j - 1) // 2, p) % p
        assert cubic_exponent(x, p) == 0
    assert j % 3 and split_seed(j) == (41, 1)
    print("Position 305, negative Jacobi bases below 41", negative)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    ctx.threads = 1
    check_tables()
    reduced()
    minimality()
    position_305()
