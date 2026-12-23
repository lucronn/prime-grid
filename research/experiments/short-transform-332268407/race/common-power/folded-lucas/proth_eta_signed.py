"""Compare the signed rotations and a ternary selector with independent counts."""

from functools import lru_cache
from math import isqrt
from time import process_time

from flint import ctx, fmpz, fmpz_poly, fmpz_series

from proth_eta import pentagonal


def signed_rows(length):
    previous = ctx.cap
    ctx.cap = length
    try:
        e = {d: fmpz_series(pentagonal(d, length)) for d in (1, 2, 3, 4, 6, 12)}
        a = -e[1]**5*e[12]**2 / (e[2]*e[4]*e[6])
        b = -4*e[3]**2*e[4]**5 / (e[1]*e[2]*e[6])
        theta = -2*e[2]**2*e[3]**2*e[12]**2 / (e[1]*e[4]*e[6]**2)
        return [[int(row[k]) for k in range(length)] for row in (a, b, theta)]
    finally:
        ctx.cap = previous


def rotated_product(length):
    """Multiply the sparse Euler and Jacobi expansions over the integers."""
    euler = [(i, a) for i, a in enumerate(pentagonal(1, length)) if a]
    result = [0]*length
    for i in range(isqrt(length//6)+1):
        index = 6*i*(i+1)
        coefficient = (-1)**i*(2*i+1)
        for j, a in euler:
            if index+j >= length:
                break
            result[index+j] += coefficient*a
    return result


def coordinates(n):
    a = b = theta = 0
    for v in range(4, isqrt(n)+1, 4):
        x = isqrt(n-v*v)
        if x*x+v*v == n:
            weight = (-1)**(v//4)
            a += weight*(x if x % 3 == 1 else -x)
            b += weight*(v if v % 3 == 1 else -v)
            theta += 2*weight
    return a, b, theta


@lru_cache(maxsize=None)
def prime_sign(p):
    for v in range(4, isqrt(p)+1, 4):
        if isqrt(p-v*v)**2+v*v == p:
            return (-1)**(v//4)
    raise AssertionError(p)


def local_product(factors):
    value = 1
    for p, e in factors:
        if p % 8 == 1:
            value *= prime_sign(p)**e*(e+1)
        elif e % 2:
            return 0
        elif p % 8 == 5:
            value *= (-1)**(e//2)
    return value


def checks(size=10_000):
    start = process_time()
    a_row, b_row, theta_row = signed_rows(size)
    euler = fmpz_poly(pentagonal(1, 3*size))*fmpz_poly(pentagonal(2, 3*size))
    rotations = [(1, -2), (-5, -2), (7, -2), (1, 10), (7, 10), (13, -2), (1, -14)]
    product = rotated_product(29*size)
    primes = hits = nonzero = checks_run = corrections = 0
    for k in range(size):
        n = 24*k+17
        a, b, theta = coordinates(n)
        assert (a, b, theta) == (a_row[k], b_row[k], theta_row[k])
        assert theta == (-1)**k*euler[3*k+2]
        assert (2*a-theta) % 3 == (2*b-theta) % 3 == 0

        h = {}
        for c, e in rotations:
            ell = c*c+e*e
            if ell > 29 and k >= 1024:
                continue
            value = product[(ell*n-37)//24]
            if n % ell == 0 and n//ell >= 37:
                extra = ell*product[(n//ell-37)//24]
                value -= extra
                corrections += int(extra != 0)
            assert 6*value == (-1)**(((2*c-e)//4-1) % 2)*(c*b-e*a)
            h[ell] = value
            checks_run += 1
        assert b == h[5]+h[29] and 2*a == 5*h[5]-h[29]

        factors = [(int(p), e) for p, e in fmpz(n).factor()]
        assert theta == local_product(factors)
        passes = all(e % 3 != 2 if p % 8 == 1 else e % 2 == 0 for p, e in factors)
        assert passes == (theta % 3 != 0)
        if fmpz(n).is_prime():
            assert passes and a*a+b*b == n and abs(theta) == 2
            primes += 1
        hits += passes
        nonzero += theta != 0
    print("Rows", size, "rotation checks", checks_run, "nonzero corrections", corrections)
    print("Primes", primes, "nonzero theta", nonzero, "mod 3 hits", hits,
          "composite hits", hits-primes)
    print("CPU seconds", round(process_time()-start, 3))


if __name__ == "__main__":
    checks()
