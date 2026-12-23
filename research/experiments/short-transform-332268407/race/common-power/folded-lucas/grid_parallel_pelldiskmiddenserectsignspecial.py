"""Fourth-root certificates for F^4-F^2+1 with a large power of two in F."""

from math import gcd, prod

from flint import arb, fmpz
from gmpy2 import powmod

from grid_parallel_pelldiskmiddenserectsign import END, ODD, ROWS, SHIFT, A, D


def admissible(f):
    return f >= 2 and (f & -f) ** 5 > 1024 * f**3


def value(f):
    return f**4 - f**2 + 1


def window_power(w, exponent, n):
    """Evaluate a positive exponent using six-bit windows on the odd part."""
    shift = (exponent & -exponent).bit_length() - 1
    odd = exponent >> shift
    powers = [1, w]
    for _ in range(2, 64):
        powers.append(powers[-1] * w % n)
    top = (odd.bit_length() - 1) // 6
    result = powers[odd >> (6 * top)]
    for i in reversed(range(top)):
        digit = (odd >> (6 * i)) & 63
        result = pow(result, 64, n)
        if digit:
            result = result * powers[digit] % n
    return pow(result, 1 << shift, n)


def order_check(f, primes, w):
    n = value(f)
    radical = prod(primes)
    z = window_power(w, f // radical, n)
    if pow(z, radical // 2, n) != n - 1:
        return False
    differences = 1
    for p in primes:
        if p != 2:
            differences = differences * (pow(z, radical // p, n) - 1) % n
    return gcd(n, differences) == 1


def verify(b, h, w):
    if b < 2 or b % 2 or h < 1:
        return False
    f = b**h
    if not admissible(f) or not 0 < w < value(f):
        return False
    primes = [int(p) for p, _ in fmpz(b).factor()]
    return order_check(f, primes, w)


def splits():
    hits = covered = 0
    for f in range(2, 4097, 2):
        n = value(f)
        covered += admissible(f)
        for u in range(1, f):
            if n % (1 + u * f) == 0:
                assert not admissible(f)
                hits += 1
    assert (hits, covered) == (23, 11)
    assert value(16) == 97 * 673
    assert order_check(16, [2], 8) and not verify(2, 4, 8)
    print("Even F through 4096, splits, covered F", 2048, hits, covered)


def reduced():
    seen = set()
    primes = first = 0
    bases = [257] + [i for i in range(2, 98) if fmpz(i).is_prime()]
    for shift in range(4, 12):
        for c in range(1, 96, 2):
            b = c << shift
            factors = [int(p) for p, _ in fmpz(b).factor()]
            for h in (2, 3, 4, 5, 6, 8, 9):
                f = b**h
                if not admissible(f) or f in seen:
                    continue
                seen.add(f)
                n = value(f)
                actual = bool(fmpz(n).is_prime())
                primes += actual
                for g in bases:
                    w = int(powmod(g, (n - 1) // f, n))
                    ok = verify(b, h, w)
                    direct = pow(w, f, n) == 1 and all(
                        gcd(n, pow(w, f // p, n) - 1) == 1 for p in factors
                    )
                    assert direct == ok
                    if ok:
                        first += g == bases[0]
                        assert actual
                        assert not verify(b, h, w * w % n)
                        break
                    if not actual:
                        break
                else:
                    raise AssertionError("No certificate found for a known prime")
    assert (len(seen), primes, first) == (820, 25, 10)
    print(
        "Distinct reduced inputs, primes certified, first-base passes",
        len(seen),
        primes,
        first,
    )


def control():
    b = 7 << 15
    f = b**64
    n = value(f)
    assert n.bit_length() == 4559
    for g in (257, 11):
        w = int(powmod(g, (n - 1) // f, n))
        assert verify(b, 64, w)
    # Independent Pocklington check using the factored part F^2 > sqrt(N).
    assert pow(11, (n - 1) // 2, n) == n - 1
    assert gcd(n, pow(11, (n - 1) // 7, n) - 1) == 1
    print("Bits in control, both witnesses verified", n.bit_length())


def budget():
    h = D // 2
    v = (END - 1) * ROWS[-1]
    upper = A * v**6
    assert D == 2 * h and SHIFT * h == 56_407_104
    assert 5 * SHIFT * h > 10 + 3 * 84_476_520
    assert h * arb(upper).log() / arb(2).log() < 84_476_520
    assert ODD * v**6 < 2**201 and 2 * ODD * v < 2**60
    assert prod((2, 3, 5, 7, 11, 13)) > END
    windows = 201 * h // 6
    assert windows * 6 == 201 * h
    products = 84_476_520 + windows + 62 + 1200
    assert products == 89_166_710
    print("Window bound, total modular product bound", windows, products)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    splits()
    reduced()
    control()
    budget()
