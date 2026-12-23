"""Check a sharp cyclotomic power bound for the clipped generalized Fermat plan."""

from contextlib import redirect_stdout
from decimal import Decimal, localcontext
from math import isqrt

from flint import fmpz
from gmpy2 import jacobi

from gfn_bases import L, YEAR
from gfn_clipped import HIGH, LOW, SHIFT
from gfn_witness_budget import two_term_rates


def limits():
    assert L == 2**22 and HIGH < 2**32
    assert 3**128 > L*2**160
    assert (2**102)**2 < (Decimal(2)+Decimal(2).sqrt())**128
    assert 6**64 > 2**160 and 3**32 < 2**80
    # E < 2^183 for a numerator and a denominator. Compare the height
    # bounds without evaluating real logarithms near a threshold.
    assert 2**(4*183+256) > 7**256
    assert 2**(4*183+512) < 7**512
    base = LOW << SHIFT
    maximum = isqrt(base//(2*L))
    assert 2*L*maximum**2 <= base < 2*L*(maximum+1)**2
    assert (SHIFT*L-6)*2 > 80*L
    print("Local square-root barrier, B lower endpoint, dense height", base, maximum)


def power():
    # Represent sqrt(-2) by X+X^3 in Z[X]/(X^4+1).
    a, c = 1, 1
    coeffs = [1, 1, 0, 1]
    for _ in range(6):
        a, c = a*a-2*c*c, 2*a*c
        square = [0]*4
        for i, x in enumerate(coeffs):
            for j, y in enumerate(coeffs):
                wrap, index = divmod(i+j, 4)
                square[index] += (-1 if wrap else 1)*x*y
        coeffs = square
        assert coeffs == [a, c, 0, c]
    assert a*a+2*c*c == 3**64
    assert max(abs(a), abs(c)) < 2**51
    print("Power coefficients", coeffs)
    return a, c


def small(a, c):
    total = proven = passes = sufficient = definite_primes = binomials = 0
    for length in (8, 16, 32, 64):
        for base in range(8, 513, 8):
            if base % 3 == 0:
                continue
            total += 1
            x = base**(length//4)
            n = x**4+1
            t = x+x**3
            assert x % 24 == 16 and t*t % n == n-2
            assert jacobi(1+t, n) == -1 and jacobi(1-t, n) == 1
            for j in range(1, length):
                v = base**j
                assert jacobi(1+v, n) == jacobi(1-v, n) == 1
                binomials += 2
            witness = (a+c*t) % n
            assert witness == pow(1+t, 64, n)
            short = pow(witness, (n-1)//128, n)
            assert short == pow(1+t, (n-1)//2, n)
            prime = bool(fmpz(n).is_prime())
            passed = short == n-1
            assert not prime or passed
            proven += prime
            passes += passed
            two = (n-1) & -(n-1)
            if (two//64)**2 > n:
                sufficient += 1
                definite_primes += prime
                assert prime == passed
    print("Cases, primes, passes, order-covered, covered primes, binomial symbols",
          total, proven, passes, sufficient, definite_primes, binomials)
    # A short representation modulo this N does not lift to a global identity.
    n = 16**4+1
    assert fmpz(n).is_prime() and jacobi(3, n) == -1
    assert pow(3, 2**11, n) == n-8 and pow(3, 2**13, n) == 16**3
    print("Local high power control", n, pow(3, 2**13, n))
    # A nonsquare at a proper divisor can still have positive Jacobi symbol at N.
    q = 167_772_161
    base = 2_564_471_957 << SHIFT
    v = pow(base, L//2, q)
    assert fmpz(q).is_prime() and v*v % q == q-1 and jacobi(1+v, q) == -1
    print("Composite control q and B^(L/2) mod q", q, v)


def pricing():
    with redirect_stdout(None):
        mixed, plain = two_term_rates()
    assert mixed < plain
    for jobs, total in ((1_689_053, "112760.60735088"), (1_706_901, "113927.50653905")):
        for steps in (5, 6, 8):
            years = jobs*steps*plain/YEAR
            assert years < 1
            print("Jobs, steps, seconds, years, saved percent", jobs, steps, round(steps*plain, 10),
                  round(years, 10), round(100*years/Decimal(total), 12))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    with localcontext() as context:
        context.prec = 55
        limits()
        small(*power())
        pricing()
