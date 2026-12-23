"""Verify the cyclotomic certificate and small masked-symbol experiments."""

from collections import Counter
from fractions import Fraction
from math import gcd, isqrt, prod

M = 332_192_808
BITS = 160_000_000


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def phi_value(factors, x, order, modulus):
    """Update Phi_(2g)(x^i) to Phi_(2gr)(x^i) for each new prime r."""
    row = [(pow(x, i, modulus) + 1) % modulus for i in range(order)]
    for r in factors:
        row = [
            row[i * r % order] * pow(value, -1, modulus) % modulus
            for i, value in enumerate(row)
        ]
    return row[1 % order]


def divisor_counts(factors, order):
    divisors = [1]
    for r in factors:
        divisors += [d * r for d in divisors]
    return Counter(d % order for d in divisors)


def certify_nonsquare(factors, p):
    assert prime(p)
    x = pow(3, pow(2, M - 1, p - 1), p)
    order = next(i for i in range(1, p) if pow(x, i, p) == 1)
    assert order % 2 == 1
    value = phi_value(factors, x, order, p)
    assert pow(value, (p - 1) // 2, p) == p - 1

    # In a quadratic character the two Moebius signs act identically.
    # Compute (C/p) independently using two short lists and a square table.
    left = divisor_counts(factors[::2], order)
    right = divisor_counts(factors[1::2], order)
    assert sum(left.values()) * sum(right.values()) == 2 ** len(factors)
    squares = {i * i % p for i in range(1, p)}
    odd = 0
    for i, a in left.items():
        for j, b in right.items():
            term = (pow(x, i * j, p) + 1) % p
            assert term != 0
            if term not in squares:
                odd += a * b
    assert odd % 2 == 1
    return value, x, order, odd


def prize_certificate():
    factors = [n for n in range(7, 278, 6) if prime(n)]
    w = prod(factors)
    assert len(factors) == 27 and w.bit_length() == 178
    assert prime(113) and (pow(2, M, 113) * w + 1) % 113 == 0
    certificate = certify_nonsquare(factors, 173)
    assert certificate == (72, 47, 43, 105_456_793)
    print("C mod 173, x, order, nonsquare terms =", certificate)
    witnesses = {
        173: [7, 43, 61, 79, 127, 139, 157, 163, 181, 199, 211, 229],
        179: [19, 37, 73, 97, 193, 223, 271, 277],
        233: [67, 151, 241],
        239: [13, 103],
        251: [109],
        263: [31],
    }
    assert sorted(r for row in witnesses.values() for r in row) == factors
    for p, removed in witnesses.items():
        for r in removed:
            assert w // r > 2**168
            certify_nonsquare([i for i in factors if i != r], p)
    print("Certified blocks =", len(factors) + 1)

    # The two contributions to TV are bounded by strict powers of two.
    assert M + 168 == 332_192_976
    assert BITS + 1 < 2**28 and M + 179 < 2**29
    first = BITS + 29 - (M + 168) // 2
    second = BITS + 28 - M + 29
    assert second < first == -6_096_459
    print("TV < 2^", first + 1, sep="")


def label(z, q, n, d):
    """None denotes a zero symbol, integers encode exponents modulo d."""
    if z % q == 0:
        return None
    root = pow(3, n // d, q)
    assert pow(root, d // 2, q) == q - 1
    residue = pow(z, (q - 1) // d, q)
    return next(k for k in range(d) if pow(root, k, q) == residue)


def test_block():
    # A second, small instance where the top multiplier is composite.
    m, w, q = 4, 13, 1249
    n = (1 << m) * w
    assert not prime(n + 1) and prime(q)
    c = (3 ** (n // 2) + 1) // (3 ** (1 << (m - 1)) + 1)
    assert c % q == 0 and c % (q * q) != 0
    assert pow(3, n, q) == 1 and all(pow(3, n // p, q) != 1 for p in (2, w))
    assert phi_value([w], pow(3, 8, 173), 43, 173) == c % 173

    # For all fixed rotations at other primes, count the regular leaves
    # where a second shift is chosen from the first order-four answer.
    base = [label(z, q, n, 4) for z in range(q)]
    checks = 0
    for multiplicity in (1, 3):
        for rotation in range(4):
            counts = Counter()
            for y in range(1, q):
                a = base[(y + 1) % q]
                if a is None:
                    continue
                first = (multiplicity * a + rotation) % 4
                b = base[(y - 1 - first) % q]
                if b is not None:
                    counts[first, (multiplicity * b) % 4] += 1
            for i in range(4):
                for j in range(4):
                    # For two shifts, the count differs from (q-1)/16
                    # by at most sqrt(q)+3. Round sqrt(q) down here
                    # since (q-1)/16 and the actual count are integers.
                    assert (q - 1) % 16 == 0
                    assert abs(counts[i, j] - (q - 1) // 16) <= isqrt(q) + 3
                    checks += 1
    print("Regular leaf checks at 1249 =", checks)


def test_full_distribution():
    # Here A=17*193, the target is 17, and 193 is the extra odd factor.
    n = 16
    a = (3 ** (n // 2) + 1) // 2
    assert a == 17 * 193 and prime(17) and prime(193)

    def phase(z, d):
        x, y = (label(z, q, n, d) for q in (17, 193))
        if x is None or y is None:
            return None
        return (x + y) % d

    # Read one low bit, refine to two, then read one at an adaptive shift.
    def transcript(y):
        lo = phase(y + 1, 2)
        hi = phase(y + 1, 4)
        if lo is None:
            assert hi is None
            return (None,)
        assert hi % 2 == lo
        return hi, phase(y - 1 - hi, 2)

    ideal = {(i, j): Fraction(1, 8) for i in range(4) for j in range(2)}
    for g in (1, 17):
        masked = Counter(g * r % a for r in range(a) if gcd(r, a) == 1)
        assert set(masked) == {y for y in range(a) if gcd(y, a) == g}
        assert len(set(masked.values())) == 1
        # A query at shift zero would immediately separate the two laws.
        assert all((phase(y, 2) is None) == (g == 17) for y in masked)
        counts = Counter(transcript(y) for y in masked)
        size = len(masked)
        tv = sum(max(Fraction(), prob - Fraction(counts[key], size))
                 for key, prob in ideal.items())
        # Bound 8*(sqrt(193)+3)/192 + 2/16, using sqrt(193) >= 13.
        assert tv < Fraction(8 * (13 + 3), 192) + Fraction(2, 16)
        print("A =", a, "| gcd =", g, "| inputs =", size, "| TV =", tv)


def test_two_families():
    # m=4, w=13. The lower factor 193 participates in both symbols.
    # Condition on identity rotations from the remaining factors.
    lower, upper = 193, 1249
    n = 16 * 13
    assert (3**8 + 1) // 2 == 17 * lower
    assert (3 ** (n // 2) + 1) % (lower * lower) != 0
    small = [label(z, lower, 16, 4) for z in range(lower)]
    shared = [label(z, lower, n, 8) for z in range(lower)]
    fresh = [label(z, upper, n, 8) for z in range(upper)]
    size = (lower - 1) * (upper - 1)
    # Query the top block first. It combines the two independently
    # oriented factors, then its answer chooses the lower shift.
    counts = Counter()
    for x in range(1, lower):
        a = shared[(x + 1) % lower]
        if a is None:
            continue
        for y in range(1, upper):
            b = fresh[(y + 1) % upper]
            if b is None:
                continue
            i = (a + b) % 8
            j = small[(x - 1 - i) % lower]
            if j is not None:
                counts[i, j] += 1
    tv = sum(max(Fraction(), Fraction(1, 32) - Fraction(counts[i, j], size))
             for i in range(8) for j in range(4))
    # Two single-shift character counts and one cross-family collision.
    assert tv <= 32 * (Fraction(3, lower - 1) + Fraction(2, upper - 1))
    print("Two families | input pairs =", size, "| TV =", tv)


if __name__ == "__main__":
    prize_certificate()
    test_block()
    test_full_distribution()
    test_two_families()
