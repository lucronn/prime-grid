"""Check the symbol restrictions on reduced primes and the full survivor mask."""

from collections import Counter
from math import gcd, prod
from pathlib import Path
from time import process_time

from flint import ctx, fmpz
from gmpy2 import legendre, powmod

from grid_parallel_pelldiskmiddenserectangle import SIDE, A, B
from grid_parallel_pelldiskmiddenserectwheel import NEW, digest, read_mask
from grid_parallel_pellprimitive import cubic_exponent

AUX = (5, 7, 11, 13)


def symbol(t, q):
    n = (1 + 3 * t * t) % q
    assert n
    return int(legendre(n, q)), cubic_exponent(t, q)


def check_values(p, delta, t, aux):
    """Compare the predicted Jacobi/cubic pair with actual powers at a prime."""
    assert (delta * delta + 3) % p == 0
    omega = (delta - 1) * pow(2, -1, p) % p
    assert all(powmod(value, (p - 1) // 6, p) == 1 for value in (2, 3, delta))
    for q in aux:
        sign, cubic = symbol(t, q)
        assert powmod(q, (p - 1) // 2, p) == sign % p
        assert powmod(q, (p - 1) // 3, p) == pow(omega, cubic, p)
    return omega


def reduced_primes():
    hist = Counter()
    for a in range(6, 326, 4):
        for b in range(5, 325, 4):
            if gcd(a, b) > 1 or (a % 3 == 0) == (b % 3 == 0):
                continue
            d = 3**b << a
            p = d + 1
            if not fmpz(p).is_probable_prime():
                continue
            # This congruence proves primality independently of the prefilter.
            z = powmod(5, d // 6, p)
            assert (z * z - z + 1) % p == 0
            t = 3 ** (b // 2) << (a // 2)
            omega = check_values(p, 3 * t, t, AUX)
            sign = 1 if powmod(2, d // 4, p) == 1 else -1
            assert powmod(3, d // 8, p) == sign % p
            free = 2 if a % 3 == 0 else 3
            assert powmod(6 // free, d // 9, p) == 1
            trit = [1, omega, omega * omega % p].index(powmod(free, d // 9, p))
            hist[free, sign, trit] += 1
    assert len(hist) == 12 and sum(hist.values()) == 66
    print("Free base, quartic sign, ninth-power counts")
    for free in (2, 3):
        for sign in (-1, 1):
            print(free, sign, [hist[free, sign, j] for j in range(3)])


def prime_counterparts():
    """Explicit prime witnesses for the same reduced composite."""
    x, b = 3, 5
    t = 3 ** (b // 2) << x
    d = 3 * t * t
    assert d + 1 == 15553 and not fmpz(d + 1).is_prime()
    for p, delta, aux in (
        (371266721857, 104929444956, (5, 7, 13)),
        (551724944833, 519606867633, (5, 11)),
    ):
        h, rem = divmod(p - 1, d)
        assert rem == 0 and h % 6 == 1 and fmpz(p).is_prime()
        check_values(p, delta, t, aux)
        u, v, w = (pow(value, h, p) for value in (2, delta, 5))
        assert pow(u, x, p) * pow(v, b, p) % p == p - 1
        assert pow(d, h, p) == p - 1
        assert pow(w, d, p) == 1
        assert all(pow(w, d // q, p) != 1 for q in (2, 3))
        print("Prime, h, projected 2, delta, 5, auxiliary checks", p, h, u, v, w, aux)


def grid():
    rows = read_mask(
        Path(__file__).with_name("grid_parallel_pelldiskmiddenserectwheel.bits")
    )
    assert len(rows) == SIDE and digest(rows) == NEW
    modulus = prod(AUX)
    period = 30
    assert all(pow(z, period, modulus) == 1 for z in (4, 9))
    masks = [sum(1 << k for k in range(i, SIDE, period)) for i in range(period)]
    hist = Counter()
    for j in range(period):
        for i, mask in enumerate(masks):
            count = sum((mask & row).bit_count() for row in rows[j::period])
            if not count:
                continue
            x, b = A // 2 + 2 * i, B + 4 * j
            assert x % 2 and b % 4 == 1 and (x % 3 == 0) != (b % 3 == 0)
            t = pow(2, x, modulus) * pow(3, b // 2, modulus) % modulus
            symbols = tuple(symbol(t, q) for q in AUX)
            assert symbols[0] in ((-1, 1), (-1, 2))
            # Modulo T = D/6, solve x*r + b*s = T/2.
            # Exactly one of x,b is a unit, giving one free parameter.
            assert gcd(x, 6) == 1 or gcd(b, 6) == 1
            hist[x % 3 == 0, symbols] += count
    assert sum(hist.values()) == 5997837
    for branch in (True, False):
        sizes = [size for (first, _), size in hist.items() if first == branch]
        print(
            "3 divides x, positions, symbol patterns, smallest, largest",
            branch,
            sum(sizes),
            len(sizes),
            min(sizes),
            max(sizes),
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = process_time()
    reduced_primes()
    prime_counterparts()
    grid()
    print("CPU seconds", process_time() - start)
