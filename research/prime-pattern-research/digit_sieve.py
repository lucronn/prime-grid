"""Finite Fourier and sieve bounds for the original binary features."""

from collections import Counter, defaultdict
from cmath import exp as cis_exp
from fractions import Fraction
from functools import cache
from itertools import product
from math import ceil, comb, cos, exp, factorial, gcd, log, log1p, pi, prod, sqrt
from random import Random
from time import process_time

from structure import primes_through


M = 166_096_404
LO = Fraction(693, 1000)
HI = Fraction(694, 1000)
TILT = Fraction(1, 10)
SIEVE_BITS = 84
TERMS = 63


def statistics(k, m):
    mask = (1 << m) - 1
    reverse = int(f"{k:0{m}b}"[::-1], 2)
    distances = []
    for shift in (3, 5):
        rotation = ((k << shift) & mask) | (k >> (m - shift))
        distances.append((k ^ rotation).bit_count())
    return (k.bit_count(), (k ^ (k >> 1)).bit_count() - 1,
            (k ^ reverse).bit_count(), *distances, (k & m).bit_count())


def neighbors(i, m):
    return [(i-1, i+2), (m-1-i, m-2-i), (i-3, i-2),
            (i+3, i+4), (i-5, i-4), (i+5, i+6)]


def swap_control():
    rng = Random(20261216)
    differences = Counter()
    for m, i in ((64, 16), (80, 21), (M, 40)):
        slots = [j for pair in neighbors(i, m) for j in pair]
        assert len(set(slots + [i, i+1])) == 14 and m >> i & 3 == 0
        if m == M:
            continue
        for bits in product((0, 1), repeat=12):
            fixed = (1 << (m-1)) + 1 + sum(b << j for j, b in zip(slots, bits))
            a = statistics(fixed + (1 << i), m)
            b = statistics(fixed + (2 << i), m)
            change = tuple(v - u for u, v in zip(a, b))
            d = [bits[j] - bits[j+1] for j in range(0, 12, 2)]
            assert change == (0, 2*d[0], 4*d[1], 2*sum(d[2:4]), 2*sum(d[4:]), 0)
            differences[change] += 1
    observed = []
    for _ in range(32):
        phase = [rng.random() for _ in range(6)]
        offset = rng.uniform(0.25, 0.75)
        mean = sum(count * abs(cos(pi * (offset + sum(t * d for t, d in zip(phase, key)))))
                   for key, count in differences.items()) / differences.total()
        assert mean <= 1 / sqrt(2) + 1e-12
        observed.append((1 + mean) / 2)
    print("Swap controls, phase vectors, max mean bound:",
          differences.total(), len(observed), max(observed))


def greedy(word, gap):
    i = count = 0
    while i + 1 < len(word):
        if word[i] != word[i + 1]:
            count += 1
            i += gap
        else:
            i += 1
    return count


def frequency_control():
    fractions = [(a, q) for q in range(3, 16, 2)
                 for a in range(1, q) if gcd(a, q) == 1]
    for gap in (2, 12):
        for length in range(2, 15):
            counts = Counter(greedy(f"{j:0{length}b}", gap) for j in range(1 << length))
            assert counts[0] == 2
            for h, total in counts.items():
                assert total <= 2 * comb(length, h) * 2**((gap-1)*h)
        # Eight initial bits separate this set. Multiplication by two
        # permutes each reduced residue system.
        length, blocks = 8, 5
        rho = (1 + 1/sqrt(2)) / 2
        totals = [0] * len(fractions)
        norms = []
        for k in range(blocks):
            exponent = k * (length + gap)
            prefixes = [(a * pow(2, exponent, q) % q << length) // q for a, q in fractions]
            assert len(set(prefixes)) == len(fractions)
            hits = [greedy(f"{w:08b}", gap) for w in prefixes]
            assert min(hits) > 0
            norms.append(sum(rho**(blocks*h) for h in hits))
            totals = [total + h for total, h in zip(totals, hits)]
        lhs = sum(rho**h for h in totals)
        assert max(norms) - min(norms) < 1e-12 and lhs <= min(norms) + 1e-12
        print("Gap, reduced frequencies, Holder sum and bound:", gap, len(fractions),
              lhs, norms[0])


def small_intervals(m, sign):
    """Trial divide the whole progression through sqrt(max N) by striking indices."""
    limit = 1 << m
    start = ((limit // 2 + 1) << m) + sign
    flags = bytearray([1]) * (limit // 4)
    for p in primes_through(limit)[1:]:
        first = -start * pow(2 * limit, -1, p) % p
        if first < len(flags):
            flags[first::p] = bytes((len(flags) - 1 - first) // p + 1)
    classes = defaultdict(list)
    for j, prime in enumerate(flags):
        classes[j.bit_count()].append((start + j * 2 * limit, prime))
    return classes.values()


def gram_control():
    frequencies = [Fraction(a, q) for q in (1, 3, 5, 7)
                   for a in range(q) if gcd(a, q) == 1]
    gain = Fraction(23, 12)
    differences = [[(a-b) % 1 for b in frequencies] for a in frequencies]
    counts = Counter()
    for m, sign in product((12, 14, 16), (1, -1)):
        for rows in small_intervals(m, sign):
            @cache
            def residues(q, primes_only):
                return Counter(n % q for n, prime in rows if prime or not primes_only)

            @cache
            def coefficient(alpha, primes_only=False):
                q = alpha.denominator
                data = residues(q, primes_only)
                return sum(c * cis_exp(2j*pi * alpha.numerator * r/q)
                           for r, c in data.items()) / len(rows)

            mass = sum(prime for _, prime in rows) / len(rows)
            energy = sum(abs(coefficient(a, True))**2 for a in frequencies)
            row_bound = max(sum(abs(coefficient(diff)) for diff in row) for row in differences)
            assert float(gain) * mass**2 <= energy + 1e-11
            assert energy <= mass * row_bound + 1e-11
            # Invert the Fourier sums for 3,5,7 and their intersections.
            # The full inclusion-exclusion is small here, so compare to gcd.
            survival = 1.0
            for q, sign_q in ((3,-1), (5,-1), (7,-1), (15,1), (21,1), (35,1), (105,-1)):
                divisible = sum(coefficient(Fraction(a, q)) for a in range(q)) / q
                survival += sign_q * divisible
            direct = sum(gcd(n, 105) == 1 for n, _ in rows) / len(rows)
            assert abs(direct - survival) < 1e-11
            counts["classes"] += 1
            counts["inputs"] += len(rows)
            counts["primes"] += sum(prime for _, prime in rows)
    print("Gram controls:", dict(counts))


def reciprocal_product_bound():
    """Elementary upper bound for the reciprocal odd-prime product to 2^84."""
    # ln 2 = 2 atanh(1/3), bounding the omitted series by a geometric tail.
    head = 2 * sum(Fraction(1, j * 3**j) for j in (1, 3, 5))
    assert LO < head < head + Fraction(2, 7 * 3**7) * Fraction(9, 8) < HI
    cutoff = 1 << 16
    primes = primes_through(cutoff)
    scale = 10**9
    theta = sum(((p**32).bit_length() - 1) * 693 * scale // (32000 * p)
                for p in primes)
    assert theta > 9_500_000_000
    assert prod(primes[1:]) < 10 * prod(p - 1 for p in primes[1:])
    excess = 2 * HI - 1 + (1 + 33 * HI) / cutoff
    assert excess < Fraction(2, 5)
    tail = (16 * HI + Fraction(2, 5) - Fraction(19, 2)) / (16 * LO) + Fraction(1, cutoff)
    reciprocal = 10 * Fraction(SIEVE_BITS, 16) * (1 + tail + tail**2/(2*(1-tail)))
    assert reciprocal < 64
    print("A(65536) lower, reciprocal Euler product upper:",
          theta / scale, float(reciprocal))
    return reciprocal


def fourier_mass(bits, tilted):
    """Round the decay factor up to a rational. Use one bound per window."""
    length = 2 * bits
    if tilted:
        gap = 2
        span = M - 2
        penalty = M - 1
        rho = 1 - 2*TILT*(1-TILT)*Fraction(29289, 100000)
    else:
        gap = 12
        span = M//2 - 20 - 40
        penalty = 1 << 200
        rho = Fraction(85356, 100000)
    blocks = span // (length + gap)
    # (1+v)^length - 1 <= length*v/(1-length*v).
    first = length * (1 << (gap-1)) * rho**blocks
    assert first < 1
    return blocks, 2 * penalty * first / (1 - first)


def project():
    reciprocal = reciprocal_product_bound()
    assert Fraction(70711, 100000)**2 > Fraction(1, 2)
    # q <= 2^(84*63) for each term of the truncated inclusion-exclusion.
    y = SIEVE_BITS * TERMS
    mean_bound = 5
    assert 6 * HI < mean_bound
    error = Fraction(mean_bound**TERMS, factorial(TERMS))
    assert error < Fraction(1, 10**40)
    for tilted in (False, True):
        screen_blocks, discrepancy = fourier_mass(y, tilted)
        assert (1 + y*HI) * discrepancy < Fraction(1, 10**40)
        print("TF84 windows and survival floor:", screen_blocks, "1/64")
    assert 1/reciprocal - 2*Fraction(1, 10**40) > Fraction(1, 64)
    minimum_prime_bits = 2*M - 1
    # Conditional scenario only. The bounds above use no prime prior.
    heuristic = exp(0.5772156649015329) * SIEVE_BITS / (2*M)
    for tilted, bits in ((False, 38000), (True, 100000)):
        blocks, delta = fourier_mass(bits, tilted)
        upper = (1 + delta) * 4 * 64 / (LO * bits)
        print("Weight only:", tilted, "windows:", blocks, "Fourier mass upper:", float(delta))
        print("Prime fraction upper, vs heuristic, 12-test union bound:",
              float(upper), float(upper)/heuristic, float(12*upper))
        assert upper < Fraction(1, 100)
        if tilted:
            assert upper < 10_000 * heuristic
    assert M < 1 << 28 and M.bit_count() + 1 <= 29
    rare = (M+1)**5 * (M.bit_count()+1) * Fraction(1 << 40, 1 << 200)
    assert rare < Fraction(1, 1 << 15)
    print("Bits of the least power of two, digits at endpoints:",
          minimum_prime_bits, [1 + int(s*log(2, 10)) for s in (minimum_prime_bits, 2*M)])
    print("Uniform proposal rare-event bound:", float(rare))
    tests = ceil(log(0.5)/log1p(-heuristic))
    print("Equal-odds heuristic, tests, T4-years including one replay:",
          heuristic, tests, (tests+1)*26.11/365.25)


def main():
    start = process_time()
    swap_control()
    frequency_control()
    gram_control()
    project()
    print("CPU seconds:", process_time() - start)


if __name__ == "__main__":
    main()
