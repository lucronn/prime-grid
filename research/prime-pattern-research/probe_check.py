"""Exhaust the small modular screens and check grouped inclusion in probe.md."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import comb, factorial, gcd, prod
from time import process_time

from binary_rank import BASE, check_prime, composite_witness, prime_certificate, timed
from character import jacobi
from digit_check import product_upper
from digit_sieve import small_intervals
from structure import primes_through


def direct(n, k, m):
    b = (k >> (m - 2)) & 1
    first = gcd(pow(k + 1 + b, 60, n) - 1, n)
    if first != 1:
        return (first,)
    c = 3 + ((k >> (1 + b)) & 1)
    denominator = gcd(k - 2, n)
    if denominator != 1:
        return (first, denominator)
    quotient = (k + c) * pow(k - 2, -1, n) % n
    return first, denominator, gcd(pow(quotient, 84, n) - 1, n)


def constants(m, sign):
    scale = 1 << m
    first = [((b + 1) * scale - sign)**60 - scale**60 for b in (0, 1)]
    divisor = -sign - 2 * scale
    last = [(c * scale - sign)**84 - divisor**84 for c in (3, 4)]
    return first, divisor, last


def translated(n, k, m, expressions):
    first, divisor, last = expressions
    high = int(k >= 3 * 2**(m-2))
    trace = [gcd(first[high], n)]
    if trace[-1] == 1:
        trace.append(gcd(divisor, n))
    if trace[-1] == 1:
        low = k // (2 << high) % 2
        trace.append(gcd(last[low], n))
    return tuple(trace)


def small_population(m, sign, time):
    with timed(time, "generate"):
        raw = [(k, (k << m) + sign) for k in range(2**(m-1) + 1, 2**m, 2)]
    with timed(time, "sieve17"):
        initial = [(k, n) for k, n in raw if all(n % q for q in BASE if q <= 17)]
    with timed(time, "sieve97 extension"):
        deeper = {n for _, n in initial if all(n % q for q in BASE if q > 17)}
    with timed(time, "probes"):
        probes = [direct(n, k, m) for k, n in initial]
    with timed(time, "independent probes"):
        expressions = constants(m, sign)
        replay = [translated(n, k, m, expressions) for k, n in initial]
        assert probes == replay
    with timed(time, "trial labels"):
        labels = {n: bool(flag) for block in small_intervals(m, sign) for n, flag in block}
        assert len(labels) == len(raw)
    retained = set()
    equalities = 0
    for (_, n), trace in zip(initial, probes):
        if trace[-1] in (1, n):
            retained.add(n)
        equalities += trace[-1] == n
    positives = {n for n, flag in labels.items() if flag}
    assert positives <= retained and positives <= deeper
    if m == 17:
        progressions(m, sign, positives)
    for _, n in initial:
        start = process_time()
        witness = composite_witness(n)
        assert (witness is None) == labels[n]
        if witness is None:
            a = prime_certificate(n, sign)
        duration = process_time() - start
        time["test17"] += duration
        if n in retained:
            time["test probes"] += duration
        if n in deeper:
            time["test97"] += duration
        if witness is None:
            with timed(time, "proof replay"):
                assert check_prime(n, sign, a, m)
    print(f"m={m} s={sign:+d}", len(raw), len(initial), len(positives),
          len(retained), len(deeper), equalities)
    return Counter(raw=len(raw), initial=len(initial), prime=len(positives),
                   probes=len(retained), deeper=len(deeper), equalities=equalities,
                   comparisons=sum(map(len, probes)))


def progressions(m, sign, primes):
    first = ((2**(m-1) + 1) << m) + sign
    step = 2**(m+1)
    indices = [(n-first)//step for n in primes]
    harmonic = sum(Q(1, i) for i in range(1, 257))
    primitive = excluded = 0
    for stride in range(1, 65):
        t = step * stride
        occupied = {i % stride for i in indices}
        fraction = Q(sum(gcd(i, t) == 1 for i in range(2 * stride)), 2 * stride)
        assert sum(Q(1, i) for i in range(1, 257) if gcd(i, t) == 1) >= fraction * harmonic
        for offset in range(stride):
            start = first + step * offset
            last = (2**(m-2) - offset - 1) // stride
            divisor = gcd(start, t)
            symbol = jacobi(stride, start)
            for j in (last//2, last):
                assert gcd(start + j*t, t) == divisor
                assert jacobi(stride, start + j*t) == symbol
            if divisor > 1:
                assert offset not in occupied and symbol == 0
                excluded += 1
            else:
                assert symbol != 0
                primitive += 1
    print(f"progressions s={sign:+d} primitive={primitive}, common divisor={excluded}")


def inclusion(indices):
    """One independent three-band Bonferroni control, truncating at two."""
    upper = [1 - n + comb(n, 2) for n in indices]
    correction = sum(comb(n, 3) * prod(upper[:i] + upper[i+1:])
                     for i, n in enumerate(indices))
    return prod(upper) - correction, prod(upper)


def band_controls(selected):
    lower = upper = Q(0)
    lower_terms = upper_terms = 0
    for bits in product((0, 1), repeat=12):
        sizes = [sum(bits[i:i+4]) for i in (0, 4, 8)]
        low, high = inclusion(sizes)
        assert low <= int(not any(bits)) <= high
        modulus = prod(p for p, flag in zip(selected, bits) if flag)
        term = Q((-1)**sum(sizes), modulus)
        if max(sizes) <= 2:
            upper += term
            upper_terms += 1
        if sum(max(0, n-2) for n in sizes) <= 1:
            lower += term
            lower_terms += 1
    length = 4096
    groups = [selected[i:i+4] for i in (0, 4, 8)]
    low_sum = high_sum = survivors = 0
    for t in range(length):
        n = (2*t + 1) * 2**19 - 1
        hits = [sum(n % p == 0 for p in block) for block in groups]
        low, high = inclusion(hits)
        low_sum += low
        high_sum += high
        survivors += not any(hits)
    assert low_sum <= survivors <= high_sum
    assert abs(lower * length - low_sum) <= lower_terms
    assert abs(upper * length - high_sum) <= upper_terms
    print("band controls: masks, progression, lower, true, upper",
          2**12, length, low_sum, survivors, high_sum)


def independent_cap():
    # Coarser elementary Euler estimate and a single 63-term truncation.
    # The ideal sum of reciprocal primes is below 8 by the product bound.
    n, bits = 2**18, 2121
    inverse = product_upper() * Q(bits, 168)
    assert inverse < sum(Q(8**i, factorial(i)) for i in range(16))
    assert 63 * bits + 128 < n
    survival = 1 / inverse - Q(8**64, factorial(64)) - Q(1, 2**128)
    cap = 4 * (1 + Q(1, 2**36)) / ((n-64) * Q(69314, 100000) * survival)
    assert cap < Q(1, 24)
    print("independent upper cap", float(cap))


def main():
    full = 673 * 545
    assert gcd(full, 21 * 32 + 1) == 673 and gcd(full, 17 * 32 + 1) == 545
    assert 673 in primes_through(673) and 545 % 5 == 0
    primes = primes_through(4096)[1:]
    dense = primes[:12]
    sparse = primes[::50][:12]
    assert prod(Q(p-1, p) for p in sparse) >= prod(Q(p-1, p) for p in dense)
    band_controls(dense)
    band_controls(sparse)
    independent_cap()
    cost = Counter()
    total = Counter()
    print("raw TF17 prime probe TF97 full-zero")
    for m, sign in product((11, 13, 17), (1, -1)):
        total.update(small_population(m, sign, cost))
    print(dict(total))
    print("phase seconds", {key: round(value, 5) for key, value in cost.items()})


if __name__ == "__main__":
    main()
