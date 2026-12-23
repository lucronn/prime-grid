"""Check extension-degree bounds for transferring a prime-order witness."""

from itertools import product
from math import gcd, isqrt, prod

from flint import ctx, fmpz, fmpz_poly


S = 136_279_841
SMALL_ORDER_CUTOFF = 851_749


def hexagon_bound(s):
    return isqrt((4*s)//3) + 1


def relation(a, s):
    """Find a primitive short relation ah = b modulo the prime s."""
    limit = hexagon_bound(s)
    best = None
    for h in range(1, limit+1):
        b = (a*h) % s
        if 2*b > s:
            b -= s
        size = max(h, abs(b), abs(h-b))
        if best is None or size < best[0]:
            best = size, h, b
    size, h, b = best
    assert size <= limit and gcd(h, b) == 1 and (a*h-b) % s == 0
    return size, h, b


def jacobi_sign(a, s):
    """Quadratic reciprocity on (2^a-1 | 2^s-1) without large integers."""
    sign = 1
    while a > 1:
        a, s = s%a, a
        sign *= -1
    assert a == 1
    return sign


def small_controls():
    cases = resultants = 0
    x = fmpz_poly([0, 1])
    for s in (5, 7, 13, 17, 19, 31, 61):
        p = (1 << s)-1
        assert fmpz(p).is_prime()
        factors = fmpz(p-1).factor()
        for a in range(2, s):
            q = (1 << a)-1
            size, h, b = relation(a, s)
            d = p-1
            for prime, _ in factors:
                r = int(prime)
                while d%r == 0 and pow(q, d//r, p) == 1:
                    d //= r
            assert pow(q, d, p) == 1
            assert jacobi_sign(a, s) == (-1 if d%2 == 0 else 1)
            phi = int(fmpz(d).euler_phi())
            assert phi*(size+1) > s-1
            cases += 1
            if d <= 1024:
                poly = (1 << max(0, -b)) * (x+1)**h - (1 << max(0, b))
                value = abs(poly.resultant(fmpz_poly.cyclotomic(d)))
                assert 0 < value <= 1 << ((size+1)*phi) and value%p == 0
                resultants += 1
    print("Direct order comparisons, explicit resultants", cases, resultants)


def small_order_options():
    """All odd divisors and totients of 2^160-1, without constructing P."""
    assert S-1 == 160*SMALL_ORDER_CUTOFF and fmpz(SMALL_ORDER_CUTOFF).is_prime()
    factors = [(int(q), int(e)) for q, e in fmpz((1 << 160)-1).factor()]
    assert all(fmpz(q).is_prime() for q, _ in factors)
    assert prod(q**e for q, e in factors) == (1 << 160)-1
    options = []
    for powers in product(*(range(e+1) for _, e in factors)):
        odd = prod(q**i for (q, _), i in zip(factors, powers, strict=True))
        if odd < SMALL_ORDER_CUTOFF:
            phi = prod((q-1)*q**(i-1) for (q, _), i in zip(factors, powers, strict=True) if i)
            assert phi == fmpz(odd).euler_phi()
            options.append((odd, phi))
    return sorted(options)


def target():
    assert fmpz(S).is_prime()
    limit = hexagon_bound(S)
    assert 3*limit*limit > 4*S
    options = small_order_options()
    for a in (None, 20_996_011, 77_232_917, 82_589_933):
        if a is None:
            size, h, b = limit, None, None
            multiplier = 1
        else:
            size, h, b = relation(a, S)
            multiplier = 2 if jacobi_sign(a, S) == -1 else 1
        required = (S-1)//(size+1)+1
        odd, phi = next((m, f) for m, f in options if f >= required)
        degree = multiplier*odd
        assert degree < SMALL_ORDER_CUTOFF
        print("a, h, b, size, minimum phi, first eligible odd part, phi, degree",
              a, h, b, size, required, odd, phi, degree)
        if a is not None:
            print("Dense element lower bound in decimal GB", (a-1)*degree/8e9)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use Python with assertions enabled")
    ctx.threads = 1
    small_controls()
    target()
