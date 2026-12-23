"""Replay the two-term exponent checks and the bounds for the denominator grid."""

from itertools import combinations
from math import gcd, lcm, prod

from flint import arb, ctx, fmpz

from grid_parallel_pellfirst import LIMIT, B, S, products

TAPS = (3, 5, 7, 11, 13, 17)


def signed_hits(n, b, s, k=1):
    """Check every odd exponent 1, 2^i+1 or 2^i-1 below 2^b+1."""
    start = pow(3, k << (s - 1), n)
    hits = {1} if start == n - 1 else set()
    current = start
    for i in range(1, b + 1):
        current = current * current % n
        if current == n - start:
            hits.add((1 << i) - 1)
        if i < b and current * start % n == n - 1:
            hits.add((1 << i) + 1)
    return hits


def tap_hits(n, b, s, k=1):
    """Independently test the compressed list by ordinary modular powers."""
    hits = set()
    for p in TAPS:
        if b % p == 0:
            u = (1 << (b // p)) + 1
            if pow(3, (k * u) << (s - 1), n) == n - 1:
                hits.add(u)
    return hits


def reduced(b, s):
    numerator = (1 << b) + 1
    support = [p for p in range(5, LIMIT + 1, 4) if fmpz(p).is_prime() and numerator % p == 0]
    denominators = [a for a in products(support, 40) if a % 3 == 2]
    primes = shortened = 0
    for a in denominators:
        n = 1 + ((numerator // a) << s)
        assert n % 12 == 5
        prime = bool(fmpz(n).is_prime())
        assert (pow(3, numerator << (s - 1), n) == n - 1) == prime
        primes += prime
        signed = signed_hits(n, b, s)
        taps = tap_hits(n, b, s)
        assert taps <= signed and bool(taps) == bool(signed)
        shortened += bool(taps)
    counts = len(denominators), primes, shortened
    assert counts == {90: (125, 7, 0), 210: (214, 1, 0)}[b]
    print("b, s, positions, primes, shortened hits", b, s, *counts)


def progression_controls():
    # Two actual primes in the same progression with opposite tap decisions.
    b, s, a = 10, 6, 41
    odd = ((1 << b) + 1) // a
    modulus = 12 * (odd << (s + 1))
    for k, expected in ((1, 648), (49, 78_400)):
        n = 1 + ((odd * k) << s)
        assert fmpz(n).is_prime() and n % modulus == 1601
        residue = pow(3, 160 * k, n)
        assert residue == expected
        assert bool(signed_hits(n, b, s, k)) == bool(tap_hits(n, b, s, k)) == (k == 49)
        print("Lift k, prime, modulus, residue", k, n, modulus, residue)

    # Check the translation period directly on a small two-subgroup union.
    b, a = 30, 402_905
    odd, remainder = divmod((1 << b) + 1, a)
    assert not remainder and odd == 2665
    indices = [odd // gcd(odd, (1 << (b // p)) + 1) for p in (3, 5)]
    assert indices == [13, 41]
    mask = bytes(any(j % q == 0 for q in indices) for j in range(odd))
    period = next(i for i in range(1, odd + 1) if mask[i:] + mask[:i] == mask)
    assert period == lcm(*indices) == 533 and sum(mask) == 265
    print("Translation count, hits, least period", odd, sum(mask), period)


def full_bounds():
    """Use the small exponent arithmetic only. Never construct a full label."""
    assert B == 2 * 3**5 * 5**2 * 7 * 11 * 13 * 17
    assert S == 125_436_326
    assert all(fmpz(p).is_prime() for p in TAPS)
    depths = sorted(S - 1 + B // p for p in TAPS)
    assert depths[-1] == 194_355_175
    assert B // 64 == 3_230_571
    print("Six squaring depths", depths)
    print("Signed weight lower bound for universal shorter exponents", B // 64)

    for p, r in combinations(TAPS, 2):
        assert gcd(B // p, B // r) == B // (p * r)
        assert min(B // p, B // r) - 64 > B // (p * r) + 1
    common = gcd(*(B // p for p in TAPS))
    assert common == 810
    print("Strict log2 lower bound on the translation period", B - 64 - common - 1)
    # K > 2^(B-64), and U_p < 2^(B/3+1). Six taps cost less than three bits.
    print("Strict log2 upper bound on the class density", B // 3 + 1 + 64 - B + 3)

    # An exceptional prime q dividing the cyclotomic index would need
    # ord_q(2) = 2B/q^v_q(2B), which exceeds q-1 for each odd q in the index.
    for p in TAPS:
        remaining = 2 * B
        while remaining % p == 0:
            remaining //= p
        assert remaining > p - 1
    phi = 2 * B // prod((2, *TAPS)) * prod(p - 1 for p in TAPS)
    assert phi == 74_649_600
    log2_min_prime = arb(2 * B + 1).log() / arb(2).log()
    degree = (phi - 3) * 2 * B / log2_min_prime
    assert degree > 1_078_400_000_000_000
    print("Cyclotomic degree, lower bound on total polynomial degree", phi, degree.str(22))


if __name__ == "__main__":
    ctx.prec = 128
    ctx.threads = 1
    full_bounds()
    for parameters in ((90, 50), (210, 110)):
        reduced(*parameters)
    progression_controls()
