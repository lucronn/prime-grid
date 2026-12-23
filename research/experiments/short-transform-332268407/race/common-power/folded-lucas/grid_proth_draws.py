"""Simultaneous Proth tests using opposite powers and a variable squaring count."""
from itertools import combinations, islice, product
from fractions import Fraction
from math import gcd, prod, isqrt
from random import Random
from statistics import median
from time import process_time, process_time_ns

from flint import ctx, fmpz, fmpz_poly

from grid_proth_cross import selector
from proth_eta_band34 import EXPONENT, LIVE, records
from proth_eta_wide import AVAILABLE, prime_prefix


def pair_product(roots, modulus):
    result = 1
    for a, b in combinations(roots, 2):
        result = result*(a+b) % modulus
    return result


def resultant_product(roots, modulus):
    # The even part stays monic. An integer lift gives the same gcd.
    assert len(roots) % 2 == 0
    polynomial = fmpz_poly([1])
    for value in roots:
        polynomial = (polynomial*fmpz_poly([-value, 1])) % modulus
    return int(selector(polynomial, modulus)) % modulus


def batch(inputs, s, draws, combine=pair_product):
    modulus = prod(inputs)
    values = [pow(y, 1 << s, modulus) for y in draws]
    possible = gcd(modulus, combine(values, modulus))
    # A zero in the input can create a spurious pair. Remove that
    # prime's entire multiplicity, even for overlapping composite labels.
    zeros = 1
    for y in draws:
        zeros = zeros*y % possible
    discard = gcd(possible, pow(zeros, 1 << 24, possible))
    return possible//discard, possible


def individual(n, s, draws):
    residues = {pow(y, 1 << s, n) for y in draws}
    return 0 not in residues and any(n-a in residues for a in residues)


def controls():
    # Every n is 17 modulo 24. The sizes ensure 2^(s+1) exceeds sqrt(n).
    rng = Random(30030)
    cases = positives = hits = false_candidates = repaired = 0
    for m in range(9, 28, 2):
        inputs = [1+((2+3*j) << m) for j in range(16)]
        primes = [n for n in inputs if fmpz(n).is_prime()]
        assert primes == [n for n in inputs if pow(3, (n-1)//2, n) == n-1]
        for s in range((m+5)//2, m):
            assert 1 << (2*s+2) > max(inputs)
            for b in (4, 8, 16):
                for trial in range(5):
                    draws = [rng.getrandbits(m+12) for _ in range(b)]
                    if trial == 1:
                        draws[:2] = [5, 10]
                    if trial == 2 and primes:
                        draws[:2] = [primes[0], 2*primes[0]]
                    answer, raw = batch(inputs, s, draws)
                    assert batch(inputs, s, draws, resultant_product) == (answer, raw)
                    expected = prod(n for n in primes if individual(n, s, draws))
                    assert answer == expected
                    for n in inputs:
                        if n not in primes:
                            assert gcd(answer, n) == 1
                            false_candidates += gcd(raw, n) > 1
                    repaired += raw != answer
                    hits += sum(answer % n == 0 for n in primes)
                    cases += len(inputs)
                    positives += len(primes)
    assert (cases, positives, hits, false_candidates, repaired) == (15_600, 2625, 613, 3207, 808)
    print("Labels checked, primes, retained primes, raw composite overlaps, corrected batches",
          cases, positives, hits, false_candidates, repaired)


def no_opposite(k, b):
    # Index by the number of distinct values seen without seeing opposites.
    row = [1]
    for _ in range(b):
        update = [0]*(len(row)+1)
        for j, count in enumerate(row):
            update[j] += j*count
            update[j+1] += (k-2*j)*count
        row = update
    return Fraction(sum(row), k**b)


def check_probabilities():
    total = 0
    for p, s in ((5, 1), (17, 2), (17, 1), (41, 2)):
        k = (p-1) >> s
        values = set(pow(y, 1 << s, p) for y in range(1, p))
        assert len(values) == k and all(p-t in values for t in values)
        for b in range(2, 6):
            missed = 0
            for draws in product(values, repeat=b):
                missed += all((a+c) % p for a, c in combinations(draws, 2))
                total += 1
            assert Fraction(missed, k**b) == no_opposite(k, b)
    assert total == 149_960
    print("Direct tuples vs exact counting recurrence", total)
    for k in (64, 256, 1024, 4096, 16384):
        b = isqrt(k)
        miss = no_opposite(k, b)
        assert 1-miss <= Fraction(b*(b-1), 2*k)
        print("Power classes, samples, exact hit probability", k, b, float(1-miss))


def timing():
    rng = Random(210)
    m = 15
    labels = [1+((2+3*j) << m) for j in range(16)]
    primes = [n for n in labels if fmpz(n).is_prime()]
    assert primes

    def direct():
        return prod(n for n in labels if pow(3, (n-1)//2, n) == n-1)

    assert direct() == prod(primes)
    for s in (m-1, m-3, m-5):
        e = m+6-s
        b = (16 if e % 2 else 12) << (e//2)
        draws = [rng.getrandbits(m+12) for _ in range(b)]
        assert (1 << (2*s+2)) > max(labels)
        answer, _ = batch(labels, s, draws)
        assert answer == prod(primes)
        print("High coverage, s, draws, primes, batch microseconds",
              s, b, len(primes), timed(lambda: batch(labels, s, draws), 3))
    for b in (8, 16, 32, 64):
        draws = [rng.getrandbits(m+12) for _ in range(b)]
        s = m-1
        assert batch(labels, s, draws) == batch(labels, s, draws, resultant_product)
        times = [timed(lambda: batch(labels, s, draws, method), 5)
                 for method in (pair_product, resultant_product)]
        print("Draws, pair loop, resultant, direct microseconds", b, *times, timed(direct, 7))


def timed(call, runs):
    timings = []
    for _ in range(runs):
        before = process_time_ns()
        call()
        timings.append((process_time_ns()-before)/1000)
    return median(timings)


def large_exponents():
    rng = Random(719)
    draws = [rng.getrandbits(48) for _ in range(12)]
    checked = 0
    labels = set()
    for j, q in islice(records(), 0, None, 109):
        assert fmpz(q).is_prime() and (1+(2+3*j)*pow(2, EXPONENT, q)) % q == 0
        labels.add(j)
        assert all(y % q for y in draws)
        for s in (83_065_262, 166_096_417, EXPONENT-1):
            values = [pow(y, pow(2, s, q-1), q) for y in draws]
            assert pair_product(values, q)
            checked += 1
    assert (len(labels), checked) == (4454, 13_368)
    print("Saved composite labels, component checks at three squaring counts", len(labels), checked)


def target():
    m = EXPONENT
    minimum = 83_065_263-1
    assert m == 332_192_807 and LIVE < 1 << 23
    assert (m+28)//34 < 1 << 24
    assert Fraction(255, 256)**2 > Fraction(127, 128)
    # In both parity cases the Poisson exponent increases with L.
    for parity, multiplier, k in ((0, 12, Fraction(3, 4)), (1, 16, Fraction(3, 2))):
        lower = 1 << 14
        assert 2*65_280 < multiplier*lower
        scaled = Fraction(127*multiplier, 128)
        exponent = scaled**2/(2*(k+2*scaled/lower))
        assert exponent > Fraction(838, 10)
        print("Parity, lower exponent", parity, float(exponent))
    assert Fraction(83800, 694) > Fraction(1207, 10)  # log 2 < 0.694
    for s in (minimum, m-1):
        e = m+28-s
        assert e % 2 == 1
        log_samples = e//2+4
        assert log_samples-m < -200 and 2*log_samples-1+s == m+34
        print("Squarings and log2 samples", s, log_samples)
    assert prime_prefix(3_840_000)-Fraction(1, 1 << 96) > Fraction(1, 2)
    writes = int(AVAILABLE*320_000_000_000*8)//(3_840_000*m)
    assert writes == 54_231
    print("Reduction in squarings per sample", 1-minimum/(m-1))
    print("Full batch writes available, lower bound in years for shortest single chain",
          writes, minimum*m*3_840_000/(8*320e9*365*86400))
    print("Strict binary exponent of hit bound for fixed polynomial tests at write cap",
          writes+1-m)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    started = process_time()
    controls()
    check_probabilities()
    target()
    large_exponents()
    timing()
    print("CPU seconds", process_time()-started)
