"""Two Vieta descents for odd paired cubic signs."""

from collections import Counter
from math import gcd, prod
from time import process_time

from flint import arb, fmpz
from gmpy2 import jacobi, mpz, powmod

from grid_eisenstein_curve import adjacent_sum, double
from grid_parallel_pelldiskmiddenserectsigneighth import affine_mul, roots
from grid_parallel_pelldiskmiddenserectsignsample import D, grid


def unit_certificate(n, f, primes, w):
    radical = prod(primes)
    z = powmod(w, f // radical, n)
    if powmod(z, radical, n) != 1:
        return False
    product = 1
    for p in primes:
        product = product * (powmod(z, radical // p, n) - 1) % n
    return product != 0


def coordinate(t, scalar, n):
    # On d*y^2=4*x^3+1 all twists have the same x-coordinate formulas.
    low = (t, 1)
    high = double(low, n)
    for bit in bin(scalar)[3:]:
        joined = adjacent_sum(low, high, t, n)
        if bit == "0":
            low, high = double(low, n), joined
        else:
            low, high = joined, double(high, n)
    return low


def normalize(point, n):
    x, z = point
    if gcd(z, n) != 1:
        return None
    return x * pow(z, -1, n) % n


def curve_certificate(n, f, primes, t, omega):
    if t is None or gcd(4 * t**3 + 1, n) != 1:
        return False
    radical = prod(primes)
    start = normalize(coordinate(t, f // radical, n), n)
    if start is None:
        return False
    top, bottom = coordinate(start, radical, n)
    if bottom or gcd(top, n) != 1:
        return False
    for p in primes:
        q = normalize(coordinate(start, radical // p, n), n)
        if q is None:
            return False
        for c in roots(p):
            x, z = coordinate(q, c, n)
            if gcd(z, n) != 1 or gcd(x - z * omega * q, n) != 1:
                return False
    return True


def test_prime_curve(n, y, f, primes, omega):
    for t in range(1, 128):
        d = 4 * t**3 + 1
        if jacobi(d, n) != 1:
            continue
        w = normalize(coordinate(t, y // f, n), n)
        if curve_certificate(n, f, primes, w, omega):
            # Independent affine group law in v^2=u^3+16*d^3.
            point = (4 * d * t % n, 4 * d * d % n)
            actual = affine_mul(point, y // f, n)
            assert actual is not None and actual[0] == 4 * d * w % n
            assert affine_mul(actual, f, n) is None
            for p in primes:
                q = affine_mul(actual, f // p, n)
                assert q is not None
                for c in roots(p):
                    assert affine_mul(q, c, n)[0] != omega * q[0] % n
            assert not curve_certificate(n, f, primes, None, omega)
            return t
    raise AssertionError("Exhausted the control seeds")


def replay():
    cols, rows = grid()
    q = min(rows)
    unit, curve = Counter(), Counter()
    seeds = []
    for i, (s, parts) in enumerate(cols.items()):
        if i % 4:
            continue
        b = 3 * s * q
        assert prod(parts) * prod(rows[q]) == b
        primes = sorted({*parts, *rows[q]})
        for degree in (3, 9):
            y = b**degree
            f = b ** ((degree + 1) // 2)
            for sign in (1, -1):
                u = sign * y
                n = u * u + u + 1
                prime = bool(fmpz(n).is_prime())
                for g in range(2, 128):
                    w = powmod(g, (n - 1) // f, n)
                    if unit_certificate(n, f, primes, w):
                        assert prime and powmod(w, f, n) == 1
                        assert all(
                            gcd(powmod(w, f // p, n) - 1, n) == 1 for p in primes
                        )
                        unit["base two" if g == 2 else "fallback"] += 1
                        break
                    if not prime:
                        unit["composite"] += 1
                        break
                else:
                    raise AssertionError("No primitive order control")
                if degree == 9:
                    omega = (-u - 1) % n
                    assert (omega * omega + omega + 1) % n == 0
                    scalar = b**3
                    if prime:
                        t = test_prime_curve(n, y, scalar, primes, omega)
                        seeds.append(t)
                        curve[sign] += 1
                    elif i % 16 == 0:
                        point = normalize(coordinate(mpz(2), y // scalar, n), n)
                        assert not curve_certificate(n, scalar, primes, point, omega)
                        curve["composite"] += 1
    assert unit == {"composite": 1413, "base two": 29, "fallback": 10}
    assert curve == {1: 9, -1: 9, "composite": 179} and max(seeds) == 10
    print("Multiplicative certificate", unit)
    print("Curve certificate, plus and minus", curve, "largest seed", max(seeds))
    for p, sign in [(5, -1), (569, 1)]:
        assert fmpz(p).is_prime()
        b = 3 * p
        y = b**81
        u = sign * y
        n = u * u + u + 1
        assert powmod(2, n - 1, n) == 1 and (n - 1) % (2 * y) == 0 and (2 * y) ** 2 > n
        assert all(gcd(powmod(2, (n - 1) // r, n) - 1, n) == 1 for r in [2, 3, p])
        f = b**41
        assert unit_certificate(n, f, [3, p], powmod(2, (n - 1) // f, n))
        seed = test_prime_curve(n, y, b**21, [3, p], (-u - 1) % n)
        print(
            "Degree 81 control, base, sign, bits, elliptic seed",
            b,
            sign,
            n.bit_length(),
            seed,
        )
    for b in (3 * min(cols) * min(rows), 3 * max(cols) * max(rows)):
        binary = arb(b).log() / arb(2).log()
        assert binary * ((D + 1) // 2) < 85447779 and binary * ((D + 3) // 4) < 42723908
        print(
            "B, lengths for unit, elliptic, projection",
            b,
            *[
                (binary * k).str(16)
                for k in ((D + 1) // 2, (D + 3) // 4, D - (D + 3) // 4)
            ],
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    start = process_time()
    replay()
    print("CPU", process_time() - start)
