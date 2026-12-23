"""Exact small surd, cell, prime-count and sieve-weight checks."""

from collections import Counter, defaultdict
from fractions import Fraction
from math import gcd, isqrt, lcm

from cf_sieve import prime_quotients
from digit_sieve import small_intervals
from structure import primes_through


def quotient_check():
    counts, sums = prime_quotients(16)
    primes = primes_through(2**16)
    index = total = 0
    for bound in sorted(counts):
        while index < len(primes) and primes[index] <= bound:
            total += primes[index]
            index += 1
        assert (counts[bound], sums[bound]) == (index, total)
    print("prime count and sum pairs", len(counts))


def surd_prefix(n, offset, q, cap):
    """Expand (offset+sqrt(n))/q directly with integer complete quotients."""
    radicand = q*q*n
    root = isqrt(radicand)
    p, denominator = offset*q, q*q
    digit = (p+root)//denominator
    previous, current = 0, 1
    digits = []
    while True:
        p = digit*denominator-p
        denominator = (radicand-p*p)//denominator
        digit = (p+root)//denominator
        previous, current = current, digit*current+previous
        if current > cap:
            return tuple(digits)
        digits.append(digit)


def rational_prefix(value, cap):
    """Euclidean algorithm on a rational interior point of the observed cell."""
    a, b = value.denominator, value.numerator
    u, v = 0, 1
    digits = []
    while b:
        digit, remainder = divmod(a, b)
        a, b = b, remainder
        u, v = v, digit*v+u
        if v > cap:
            break
        digits.append(digit)
    return tuple(digits)


def cells(n, counts, seen, failures):
    integer = isqrt(n)
    cuts = [(isqrt(n*d*d)-d*integer, d) for d in range(1, 17)]
    left = max(Fraction(a, d) for a, d in cuts)
    right = min(Fraction(a+1, d) for a, d in cuts)
    assert right-left >= Fraction(1, 16**2)
    midpoint = (left+right)/2
    for q in (1, 2, 3, 5, 6, 10, 15):
        for offset in range(q):
            residue = (integer+offset) % q
            proxy = (residue+midpoint)/q
            assert rational_prefix(proxy, 8) == surd_prefix(n, offset, q, 8)
            counts["prefixes"] += 1
            long = surd_prefix(n, offset, q, 16)
            key = q, offset, residue, left
            other, digits = seen.setdefault(key, (n, long))
            if digits != long and not failures:
                failures.append((other, n, q, offset, str(left), str(right), digits, long))


def translation(values, m, counts):
    # Directed integer rounding controls every real square root to <1/scale.
    scale = 2**40
    y = [isqrt(n*scale**2) for n in values]
    for j in range(len(values)-7):
        start = j-j % 4
        if j == start:
            continue
        for h in range(1, 8):
            drift = abs((y[j+h]-y[j]) - (y[start+h]-y[start]))
            assert (drift+2)*2**m <= 3*h*(j-start)*scale
            counts["translations"] += 1


def weight_controls(values, labels, counts):
    # Only primes 7, 11, 13 remain in the level-13 weights after trial through 5.
    primes = (7, 11, 13)
    normalizer = 1 + sum(Fraction(1, p-1) for p in primes)
    weights = {p: -Fraction(p, p-1)/normalizer for p in primes}
    weights[1] = Fraction(1)
    terms = [(lcm(d, e), a*b) for d, a in weights.items() for e, b in weights.items()]
    assert sum(w/modulus for modulus, w in terms) == 1/normalizer
    factor = sum(Fraction(1, modulus) for modulus, _ in terms)
    groups = defaultdict(list)
    for j, n in enumerate(values):
        if gcd(n, 15) == 1:
            groups[j % 15, isqrt(n) % 2, isqrt(4*n) % 2].append(n)
    for group in groups.values():
        size = len(group)
        hits = sum(labels[n] for n in group)
        direct = sum(sum(w for d, w in weights.items() if n % d == 0)**2 for n in group)
        amounts = {d: sum(n % d == 0 for n in group) for d, _ in terms}
        expanded = sum(w*amounts[d] for d, w in terms)
        deviation = max(abs(d*count-size) for d, count in amounts.items())
        assert hits <= direct == expanded <= size/normalizer + deviation*factor
        counts["cells"] += 1
        counts["TF5 survivors"] += size
        counts["TF5 primes"] += hits


def main():
    quotient_check()
    counts, seen, failures = Counter(), {}, []
    for m in (6, 7, 8, 9, 10, 12, 14):
        labels = {n: prime for rows in small_intervals(m, 1) for n, prime in rows}
        values = sorted(labels)
        counts["trial labels"] += len(labels)
        if m <= 10:
            for n in values:
                cells(n, counts, seen, failures)
        if m >= 10:
            translation(values, m, counts)
            weight_controls(values, labels, counts)
    assert failures
    print("arithmetic controls", dict(counts))
    print("cap 16 counterexample, N pair, q, offset, cuts, two digit lists", failures[0])


if __name__ == "__main__":
    main()
