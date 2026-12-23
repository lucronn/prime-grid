"""Deterministic small Pell-family certificates using known parts of n-1 and n+1."""

from math import gcd, isqrt, lcm, prod
from time import process_time

from flint import fmpz, fmpz_mat, fmpz_poly


def parts(p):
    """Split Y_d by divisors of d before bounded small-factor searches."""
    x, y = 1, 0
    blocks = {}
    primes = {2, 3, p}
    for i in range(1, p+2):
        x, y = 2*x+3*y, x+2*y
        if i == p:
            n = x//2
        if (p-1) % i and (p+1) % i:
            continue
        old = prod(value for d, value in blocks.items() if i % d == 0)
        block, rem = divmod(y, old)
        assert rem == 0
        blocks[i] = block
        if block > 1:
            effort = 32 if block.bit_length() <= 330 else 18
            for factor, _ in fmpz(block).factor_smooth(effort):
                if factor.is_prime():
                    primes.add(int(factor))
    assert fmpz(p).is_prime()
    return n, sorted(primes, reverse=True)


def powers(value, primes):
    """Use each known prime with its full exponent in value."""
    result = {}
    for r in primes:
        if value % r == 0:
            part = 1
            while value % r == 0:
                value //= r
                part *= r
            result[r] = part
    return result


def trace(x, exponent, n):
    """Return z^exponent + z^(-exponent) for z+z^(-1)=x."""
    left, right = 2, x
    for bit in bin(exponent)[2:]:
        middle = (left*right-x) % n
        if bit == "1":
            left, right = middle, (right*right-2) % n
        else:
            left, right = (left*left-2) % n, middle
    return left


def certify_orders(n, factors, plus):
    """Certify full prime powers in orders of units modulo EVERY prime dividing n."""
    exponent = n+1 if plus else n-1
    tolerance = 2 if plus else 1
    apply = trace if plus else pow
    if plus:
        d = next(d for d in range(2, 1000) if fmpz(d).jacobi(n) == -1)
    available = set(factors)
    full_checks = 0
    for a in range(2, 128):
        if not available:
            break
        base = a
        if plus:
            if gcd(a*a-d, n) != 1:
                continue
            base = (2*(a*a+d)*pow(a*a-d, -1, n)) % n
        assert apply(base, exponent, n) == tolerance
        full_checks += 1
        for r in sorted(available):
            if gcd(n, apply(base, exponent//r, n)-tolerance) == 1:
                available.remove(r)
    assert not available
    return prod(factors.values()), full_checks


def small_factor(n, modulus, c):
    """Exclude a divisor in [2,sqrt(n)] congruent to c mod modulus, or return one."""
    assert 0 < c < modulus and gcd(n, modulus) == 1
    if 1 < c <= isqrt(n) and n % c == 0:
        return c
    upper = (isqrt(n)-c)//modulus
    if upper < 1:
        return None
    offset = (c*pow(modulus, -1, n)) % n
    reduced = fmpz_mat([[n, 0, 0], [offset, 1, 0], [0, offset, upper]]).lll(gram="exact")
    row = [int(reduced[0, j]) for j in range(3)]
    assert row[2] % upper == 0 and 0 < sum(map(abs, row)) < modulus
    row[2] //= upper
    poly = fmpz_poly(row)
    assert poly(-offset) % n == 0
    for x, _ in poly.roots():
        q = c + modulus*int(x)
        if 2 <= q <= isqrt(n) and n % q == 0:
            return q
    return None


def prove(p):
    n, primes = parts(p)
    minus = powers(n-1, primes)
    lower, checks = certify_orders(n, minus, False)
    if lower*lower > n:
        return n, lower.bit_length(), 0, lower.bit_length(), checks
    plus = powers(n+1, primes)
    upper, more = certify_orders(n, plus, True)
    modulus = lcm(lower, upper)
    for c in (1, n % modulus):
        assert small_factor(n, modulus, c) is None
    return n, lower.bit_length(), upper.bit_length(), modulus.bit_length(), checks+more


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the arithmetic checks")
    start = process_time()
    for c in (1, 7, 121):
        m = 1 << 24
        left = 5*m+c
        right = 8*m+1
        assert small_factor(left*right, m, c) == left
    for p in (5, 7, 11, 13, 17, 19, 79, 151, 199, 233, 251, 317, 863, 971):
        n, lower, upper, combined, checks = prove(p)
        # Independent exact evaluation of X_p using a 2 by 2 matrix.
        matrix = fmpz_mat([[2, 3], [1, 2]])**p
        assert matrix[0, 0] == 2*n and n > 1
        print("p, bits, minus, plus, combined, bases", p, n.bit_length(), lower,
              upper, combined, checks)
    print("CPU seconds", round(process_time()-start, 4))
