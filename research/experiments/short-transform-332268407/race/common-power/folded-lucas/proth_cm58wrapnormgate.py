"""Norm support for rational screens on a quadratic family of Proth candidates."""

from collections import Counter
from math import factorial, gcd, isqrt
from time import process_time

from flint import arb, ctx, fmpz, fmpz_mod_poly_ctx, fmpz_poly

from proth_cm58wrapchirp import FIRST, M, T, WITNESSES, lucas_pair
from proth_cm58wraprange import HIGH, N, support_constants


def homogeneous_norm(poly, d):
    """Norm of d^degree P(W/d) computed by Horner's rule with W^2 = -58."""
    a = b = 0
    power = 1
    for coefficient in reversed(poly.coeffs()):
        a, b = int(coefficient) * power - 58 * b, a
        power *= d
    return a * a + 58 * b * b


def scaled_checks():
    x = fmpz_poly([0, 1])
    denominator = x - 2
    # P_j = (X-2)^(j-1) U_j((X+1)/(X-2)).
    previous, current = fmpz_poly([0]), fmpz_poly([1])
    numerators = []
    for j in range(2, 14):
        previous, current = current, (x + 1) * current - denominator**2 * previous
        numerators.append(current)

    split = [p for p in range(3, 200, 2)
             if fmpz(p).is_prime() and fmpz(-58).jacobi(p) == 1]
    counts = Counter()
    roots = Counter()
    failures = []
    for m in range(5, 22, 2):
        c = 29 << m
        d = 58 << ((m - 1) // 2)
        family = 1 + c * x**2
        assert d * d == 58 * c
        reduced = {p: [a for a in range(p) if (1 + c * a**2) % p == 0] for p in split}
        resultants = []
        for poly in [denominator, *numerators, family, family * (x + 1)]:
            res = int(family.resultant(poly))
            assert homogeneous_norm(poly, d) == 58**poly.degree() * res
            if res == 0:
                assert poly % family == 0
                counts["zero resultant"] += 1
                continue
            resultants.append(res)
            for p, pair in reduced.items():
                assert len(pair) == 2
                hits = sum(int(poly(a)) % p == 0 for a in pair)
                assert (res % p == 0) == (hits > 0) and res % p**hits == 0
                roots[hits] += 1

        for s in range(1, isqrt(((1 << m) - 1) // 29) + 1, 6):
            n = 1 + c * s**2
            counts["labels"] += 1
            divisor = gcd(s - 2, n)
            assert resultants[0] % divisor == 0
            if divisor > 1:
                assert divisor < n
                failures.append((m, s, divisor))
                continue
            trace = (s + 1) * pow(s - 2, -1, n) % n
            for j, (poly, res) in enumerate(zip(numerators, resultants[1:], strict=True), 2):
                value = int(lucas_pair(j, trace, n)[0])
                assert int(poly(s)) % n == pow(s - 2, j - 1, n) * value % n
                factor = gcd(n, value)
                assert res % factor == 0
                counts["values"] += 1
                counts["proper gcd"] += 1 < factor < n
    print("Scaled checks, nonunit denominators, root counts", counts, failures, roots)
    assert failures and counts["proper gcd"] and counts["zero resultant"] == 18


def projected_lucas(d, modulus):
    """Compute U_T((W+D)/(W-2D)) in the quadratic ring modulo p^3."""
    ring = fmpz_mod_poly_ctx(modulus)
    w = ring.gen()
    relation = w * w + 58
    inverse_norm = pow(4 * d * d + 58, -1, modulus)
    trace = (w + d) * (-w - 2 * d) * inverse_norm % relation
    # The coefficient of Y in Y^T modulo Y^2 - trace*Y + 1 is U_T.
    a, b = ring([1]), ring([])
    for bit in bin(T)[2:]:
        a, b = (a * a - b * b) % relation, (2 * a * b + trace * b * b) % relation
        if bit == "1":
            a, b = -b, (a + trace * b) % relation
    return int(b[0]), int(b[1])


def target_checks():
    counts = Counter()
    for i, p in WITNESSES:
        s = FIRST + 6 * i
        assert p > HIGH and fmpz(p).is_prime()
        assert (1 + 29 * s**2 * pow(2, M, p)) % p == 0
        modulus = p**3
        d = 58 * pow(2, (M - 1) // 2, modulus) % modulus
        a, b = projected_lucas(d, modulus)
        hits = []
        for root in (s, -s):
            trace = (root + 1) * pow(root - 2, -1, p) % p
            value = int(lucas_pair(T, trace, p)[0])
            assert (a + b * d * root) % p == value
            hits.append(int(value == 0))
        assert gcd(a * a + 58 * b * b, modulus) == p**sum(hits)
        counts[tuple(hits)] += 1
    print("Known divisors by actual and opposite root", counts)
    assert counts == {(1, 0): 5, (0, 1): 3, (1, 1): 3, (0, 0): 3}


def gain_bound(y):
    """Evaluate the split-prime support inequality of proth_cm58wraprange.md."""
    assert y >= 70
    t = y * arb(2).log()
    z = min(11 * t / 1000, arb(6))
    integral = sum((-1)**(j + 1) * z**j / (j * factorial(j)) for j in range(1, 36))
    loss = arb(32769) / 32767 * (40 * z / y + integral)
    mass = ((1 + t / z) * arb(43) / 100).log() - arb(231) / 100 + loss
    return (HIGH * mass / (HIGH - 2) + arb(2001) / (1000 * y)).exp()


def bounds():
    support_constants()
    assert 6 * (M + 101) < 2**31
    assert M + 135 < 2**29
    fixed = ((M + 135) * T).bit_length()
    menu = 130 + 29 + 2 * (T - 1).bit_length()
    assert fixed == 86 and menu == 275
    single = ((M + 135) * arb(2).log() / ((HIGH - 2) * arb(HIGH).log())).exp()
    print("One linear polynomial, two linear polynomials", single, single**2)
    assert single < arb(1011822) / 10**6 and single**2 < arb(1023783) / 10**6
    for y in (fixed, menu, 2_000_057, 7_000_057, 7_055_941, 7_055_942):
        print("Support exponent and modeled odds bound", y, gain_bound(y))
    prior = arb(178825) / (100000 * N)
    needed = 1 - arb(2)**(-arb(1) / 12)
    target = needed * (1 - prior) / (prior * (1 - needed))
    assert gain_bound(7_055_941) < target < gain_bound(7_055_942)
    print("Target odds, single and full-menu gate cutoffs", target,
          7_055_941 - 31, 7_055_941 - 31 - 26)


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 100
    start = process_time()
    scaled_checks()
    target_checks()
    bounds()
    print("CPU seconds", round(process_time() - start, 4))
