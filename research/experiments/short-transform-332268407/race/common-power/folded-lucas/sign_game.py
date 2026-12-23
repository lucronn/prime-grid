"""Replay the two blinded sign queries, the exact CRT bounds and shifted-character tests."""

from collections import Counter, defaultdict
from fractions import Fraction
import json
from math import ceil, gcd, isqrt, prod
from pathlib import Path
from random import Random
import sys

from flint import fmpz


PRIMES = [(1073741873, 32), (1073741849, 40), (1073741825, 48), (1073741843, 56)]
OUTPUT = Path(__file__).with_suffix(".json")


def jacobi(x, n):
    return int(fmpz(x).jacobi(fmpz(n)))


def tag(b, k, m):
    """Quadratic reciprocity with n = k*2^m-1 congruent to 3 mod 4."""
    residue = (k * pow(2, m, b) - 1) % b
    sign = 1 if b % 4 == 1 else -1
    return sign * jacobi(residue, b)


def label(t, u, d, n):
    return u * (t * t + d) % n, u * t % n


def shifted(x, z, r, n):
    value = z * (x + 2 * r * z) % n
    if not value:
        value = z * (x - 2 * r * z) % n
    return jacobi(value, n) or 1


def predictors(x, z, d, k, m):
    """Public input only. Two reductions of d approximate the exact shift."""
    p = (k << m) - 1
    r = pow(d, (p + 1) // 4, p)
    assert r * r % p == d % p
    return {
        "full_power": shifted(x, z, r, p),
        "integer_root": shifted(x, z, isqrt(d % p), p),
        "scaled_root": shifted(x, z, isqrt(k * d % p) << (m // 2), p),
        "half_power": shifted(x, z, pow(d, (p + 1) // 8, p), p),
    }


def prime_trials():
    rng = Random(903413)
    pool = []
    while len(pool) < 128:
        b = rng.getrandbits(128) | (1 << 127) | 1
        if fmpz(b).is_prime():
            pool.append(b)
    assert len(set(pool)) == len(pool)
    rows = []
    trials = 1024
    for k, m in PRIMES:
        p = (k << m) - 1
        assert fmpz(p).is_prime() and p % 8 == 7
        signs = {b: tag(b, k, m) for b in pool}
        assert all(signs[b] == jacobi(b, p) != 0 for b in pool)
        signed = [b * signs[b] for b in pool]
        correct = Counter()
        passes = Counter()
        for _ in range(trials):
            t, u, v, w = (rng.randrange(1, p) for _ in range(4))
            sigma = rng.choice((-1, 1))
            b = rng.choice(pool)
            a = sigma * b
            other = a * w**2 * t % p
            answer = sigma * signs[b]
            assert jacobi(t, p) * jacobi(other, p) == answer
            predictions = []
            for root, blind in ((t, u), (other, v)):
                d = rng.choice(signed)
                x, z = label(root, blind, d, p)
                values = predictors(x, z, d, k, m)
                # Independent verification from the unknown t via Euler's criterion.
                truth = 1 if pow(root, (p - 1) // 2, p) == 1 else -1
                for name, value in values.items():
                    correct[name] += int(value == truth)
                predictions.append(values)
            left, right = predictions
            for name in left:
                passes[name] += int(left[name] * right[name] == answer)
        assert correct["full_power"] == 2 * trials and passes["full_power"] == trials
        rows.append(dict(k=k, m=m, trials=trials, signs_correct=correct, passes=passes))
    return rows


def exact_games():
    """Build the best sign table by counting labels, then compare two trial calculations."""
    rows = []
    for factors in ((7,), (3, 5), (23,), (3, 13), (5, 11), (3, 3, 7), (5, 5, 7), (3, 5, 17)):
        n = prod(factors)
        assert n % 8 == 7
        units = [a for a in range(1, n) if gcd(a, n) == 1]
        primes = [b for b in (37, 41, 43, 47, 53, 59, 61) if n % b]
        chi = {a: jacobi(a, n) for a in units}
        total = len(primes) * len(units)
        sums = Counter()
        collisions = 0
        for b in primes:
            d = b * chi[b % n]
            votes = Counter()
            for t in units:
                for u in units:
                    votes[label(t, u, d, n)] += chi[t]
            collisions += sum(value == 0 for value in votes.values())
            for t in units:
                sums[t] += sum(1 if votes[label(t, u, d, n)] >= 0 else -1 for u in units)
        correlation = Fraction(sum(sums[t] * chi[t] for t in units), len(units) * total)
        support = [p for p, exponent in Counter(factors).items() if exponent % 2]
        good = sum(all(jacobi(b * chi[b % n], p) == 1 for p in support) for b in primes)
        assert correlation == Fraction(good, len(primes))
        # Enumerate all t,w and twists, using exact counts over independent blindings.
        multiplier = Counter()
        for b in primes:
            for sigma in (-1, 1):
                for w in units:
                    multiplier[sigma * b * w * w % n] += 1
        direct = sum(count * chi[a] * sum(sums[t] * sums[t * a % n] for t in units)
                     for a, count in multiplier.items())
        direct = Fraction(direct, sum(multiplier.values()) * len(units) * total**2)
        spectral = 0
        distinct = sorted(set(factors))
        for mask in range(1, 1 << len(distinct)):
            parts = [p for i, p in enumerate(distinct) if mask & (1 << i)]
            character = {t: prod(jacobi(t, p) for p in parts) for t in units}
            if character[n - 1] == 1:
                continue
            coeff = Fraction(sum(sums[t] * character[t] for t in units), total * len(units))
            bias = Fraction(sum(chi[b % n] * character[b % n] for b in primes), len(primes))
            spectral += coeff**2 * bias
        assert direct == spectral == correlation**2
        passed = (1 + direct) / 2
        assert (passed == 1) == (len(support) == 1)
        rows.append(dict(n=n, tied_labels=collisions, optimal_sign=str(correlation),
                         trial_pass=str(passed)))
    return rows


def shift_controls():
    checks = 0
    for p in (7, 23, 31, 47, 71, 79):
        for d in sorted({r * r % p for r in range(1, p)}):
            trace = defaultdict(int)
            root = pow(d, (p + 1) // 4, p)
            for t in range(1, p):
                y = (t + d * pow(t, -1, p)) % p
                trace[y] += jacobi(t, p)
                assert shifted(y, 1, root, p) == jacobi(t, p)
            for y in range(p):
                assert trace[y] == jacobi(y + 2 * root, p) + jacobi(y - 2 * root, p)
            for r in range(p):
                mass = sum(weight * jacobi(y + 2 * r, p) for y, weight in trace.items())
                assert mass == (p - 2 if r * r % p == d else -2)
                checks += 1
    return checks


def transform_controls():
    """Direct matrix products and integer Born weights for the two hidden shifts."""
    checks = 0
    for p in (7, 23, 31, 47, 71, 79):
        chi = [jacobi(t, p) for t in range(p)]
        matrix = [[chi[(y - a) % p] for y in range(p)] for a in range(p)]
        for a, row in enumerate(matrix):
            for b, other in enumerate(matrix):
                assert sum(x * y for x, y in zip(row, other)) == p * (a == b) - 1
        for root in range(1, (p + 1) // 2):
            d = root**2 % p
            labels = [(t + d * pow(t, -1, p)) % p for t in range(1, p)]
            good = [shifted(y, 1, root, p) for y in range(p)]
            for signs in (good, [-v if y % 5 == 0 else v for y, v in enumerate(good)]):
                correlation = sum(chi[t] * signs[y] for t, y in enumerate(labels, 1))
                overlaps = [sum(u * v for u, v in zip(row, signs)) for row in matrix]
                assert sum(x * x for x in overlaps) + sum(signs)**2 == p**2
                weight = 0
                for a, x in enumerate(overlaps):
                    if a * a % p == 4 * d % p:
                        assert (a * pow(2, -1, p))**2 % p == d
                        weight += x * x
                assert 2 * weight >= correlation**2
                checks += 1
    return checks


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record for the first run only.")
    delta = Fraction(1, 1 << 30)
    conditional = (1 + ((1 + delta) / 2)**2 + delta) / 2
    nonunit = 4 * (332192839 // 30) * delta
    bound = conditional + nonunit * (1 - conditional)
    assert bound < Fraction(641, 1000)
    # A linear interval probe costs at most 29 bits in Fourier mass plus a
    # binary split. Five million such steps and total degree up to 2^1,000,000.
    assert 30 * 5_000_000 + 1_000_000 + 6 + 15_096_000 < (332192808 + 30) // 2
    assert transform_controls() == 252
    result = dict(prime_trials=prime_trials(), unit_games=exact_games(),
                  shift_checks=shift_controls(), upper_ppb=ceil(10**9 * bound))
    if sys.argv[1:]:
        with OUTPUT.open("x") as out:
            json.dump(result, out, indent=2)
            out.write("\n")
    assert result == json.loads(OUTPUT.read_bytes())
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
