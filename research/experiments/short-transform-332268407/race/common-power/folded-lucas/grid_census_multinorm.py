"""Local controls for multiquadratic norms with independent coefficients."""

from collections import Counter
from itertools import product
from math import gcd, prod
from time import process_time

from flint import arb, ctx, fmpz, fmpz_poly

from construction_short import mertens_error


RADICANDS = (-1, 2, 3, 5, 7, 11, 13, 17, 19, 23,
             29, 31, 37, 41, 43, 47, 53, 59, 61, 67)


def norm_poly(radicands, coefficients):
    """Successively replace F(x) by F(x + ar)F(x - ar) for r^2 = d."""
    x = fmpz_poly([0, 1])
    polynomial = x
    for d, a in zip(radicands, coefficients, strict=True):
        real = fmpz_poly()
        radical = fmpz_poly()
        for term in reversed(polynomial.coeffs()):
            real, radical = (x * real + d * a * radical + term,
                             x * radical + a * real)
        polynomial = real**2 - d * radical**2
    return polynomial


def signed_roots(radicands, q):
    """Coordinates of square roots in F_q[r] with r^2 a nonsquare."""
    squares = {x * x % q: x for x in range(q)}
    nonsquare = next(x for x in range(2, q) if x not in squares)
    roots = []
    for d in radicands:
        assert d % q
        if d % q in squares:
            roots.append((squares[d % q], 0))
        else:
            roots.append((0, squares[d * pow(nonsquare, -1, q) % q]))
    return roots


def finite_control(radicands, q):
    roots = signed_roots(radicands, q)
    degree = 2**len(radicands)
    split = all(imaginary == 0 for _, imaginary in roots)
    singular = simple = 0
    for coefficients in product(range(q), repeat=len(radicands)):
        sums = [(0, 0)]
        for coefficient, (real, imaginary) in zip(coefficients, roots, strict=True):
            sums = [(x + sign * coefficient * real, y + sign * coefficient * imaginary)
                    for x, y in sums for sign in (-1, 1)]
        multiplicity = Counter(-x % q for x, y in sums if y % q == 0)
        polynomial = norm_poly(radicands, coefficients)
        derivative = polynomial.derivative()
        for x in range(q):
            n = int(polynomial(x))
            count = multiplicity[x]
            assert (n % q == 0) == (count > 0)
            assert (gcd(n, int(derivative(x))) % q == 0) == (count >= 2)
            if count >= 2:
                assert n % (q * q) == 0
                singular += 1
            if count == 1:
                assert split
                simple += 1
    total = q ** (len(radicands) + 1)
    assert singular * 2 * q**2 <= degree * (degree - 1) * total
    if split:
        assert simple * q**2 >= degree * (q - degree + 1) * total
    return total, simple, singular


def integer_control():
    radicands = (-1, 2, 3)
    mod = 6
    tested = rejected = primes = 0
    for coefficients in product(range(mod, mod * 7, mod), repeat=3):
        polynomial = norm_poly(radicands, coefficients)
        derivative = polynomial.derivative()
        for x in range(1, mod * 6, mod):
            n = int(polynomial(x))
            assert n % mod == 1
            prime = fmpz(n).is_prime()
            common = gcd(n, int(derivative(x)))
            if common != 1:
                assert not prime
                rejected += 1
            else:
                for p, _ in fmpz(n).factor():
                    assert all(pow(d, (int(p) - 1) // 2, int(p)) == 1 for d in radicands)
            primes += prime
            tested += 1
    print("Integer tests, rejected by derivative, primes", tested, rejected, primes)


def density_control():
    ctx.prec = 144
    degree = 2 ** len(RADICANDS)
    assert all(fmpz(p).is_prime() for p in RADICANDS[1:])
    assert len(set(RADICANDS)) == len(RADICANDS)
    wheel = prod(p for p in range(2, 140) if fmpz(p).is_prime())
    assert wheel < 2**190
    assert 317 * degree * arb(2).log() > 100_000_000 * arb(10).log()
    cutoff = 2**76
    u = arb(cutoff).log()
    assert u > 52
    log_disc = degree * arb(degree).log() + degree // 2 * arb(abs(prod(RADICANDS))).log()
    assert 1 / (2 * arb.pi()) + arb(2) / 52 < arb(1) / 5
    assert 1 / (8 * arb.pi()) + arb(2) / 52**2 + arb(1) / 52 < arb(1) / 16
    c = arb(51) / 50
    assert 1 + 1 / u < c
    tail = ((2 + 2*c) * log_disc / 5
            + (degree + 1) * ((2 + 2*c) * u + 4*c) / 16) / 2**38
    pairs = degree * (degree - 1) // 2
    assert pairs < cutoff
    primitivity = (arb(pairs) / cutoff).exp()
    assert primitivity < arb("1.000000000008")
    tail += arb(2 * pairs + 1) / cutoff
    assert tail.exp() < arb("1.000183")
    cap = arb("93.843")
    total = u * (arb.const_euler() + mertens_error(76) + tail).exp()
    assert total < cap
    probability = cap / (99_999_999 * arb(10).log())
    attempts = -arb(2).log() / (1 - probability).log()
    assert 1_700_744 < attempts < 1_700_745
    print("Primitive gain, tail ratio, multiplier, independent threshold")
    print(primitivity, tail.exp(), total, attempts)


if __name__ == "__main__":
    start = process_time()
    density_control()
    cases = {(-1, 2): (3, 5, 7, 11, 13, 17, 41), (-1, 2, 13): (3, 5, 7, 11, 17)}
    totals = Counter()
    for radicals, primes in cases.items():
        for q in primes:
            counts = finite_control(radicals, q)
            totals.update(dict(zip(("inputs", "simple", "singular"), counts, strict=True)))
            print(radicals, q, *counts)
    print(totals)
    integer_control()
    print("CPU seconds", process_time() - start)
