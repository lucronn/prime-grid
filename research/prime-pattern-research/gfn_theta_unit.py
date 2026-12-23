"""Check odd powers of integral negative Pell units at even perfect powers."""

from fractions import Fraction as F
from math import comb, gcd, isqrt, log, sqrt


def v2(n):
    assert n > 0
    return (n & -n).bit_length()-1


def quotient(a, p):
    return sum(comb(p, j)*a**(j-1)*(a*a+1)**((p-j)//2)
               for j in range(1, p+1, 2))


def coordinate(a, n):
    # Both conjugates satisfy t^2 = 2at+1.
    prev, current = 1, a
    for _ in range(1, n):
        prev, current = current, 2*a*current+prev
    return current


def multiply(a, n):
    d = a*a+1
    x, y = 1, 0
    for _ in range(n):
        x, y = a*x+d*y, x+a*y
    assert x*x-d*y*y == (-1)**n
    return x


def inverse(x, p):
    h = 1 << v2(x)
    low = 0
    high = 1 << ((x.bit_length()+p-1)//p)
    while low+1 < high:
        mid = (low+high)//2
        if coordinate(h*mid, p) <= x:
            low = mid
        else:
            high = mid
    return low*h if low and coordinate(low*h, p) == x else None


def powers():
    tests = shared = 0
    for p in (3, 5, 7, 11, 13, 17, 19, 23):
        for a in range(2, 257, 2):
            f = quotient(a, p)
            x = a*f
            assert x == coordinate(a, p) == multiply(a, p)
            assert f > p and (f-p) % (a*a) == 0
            assert v2(x) == v2(a)
            assert gcd(a, f) == gcd(a, p)
            if a % p == 0:
                assert f % (p*p) == p
                shared += 1
            assert inverse(x, p) == a
            tests += 1
    assert quotient(6, 9) % 9 == 0
    assert coordinate(4, 3) == 268 and 268**2+1 == 17*65**2
    print("Proper powers, common prime", tests, shared)


def bases():
    for s in range(2, 6):
        k = 1 << s
        limit = min(2048, 1 << (2*k-s-1))
        checked = old_failed = 0
        for base in range(2, limit+1, 2):
            x = base**k
            h = v2(x)
            old_failed += (1 << (3*h)) <= x
            for p in range(3, (x.bit_length()-1)//h+1, 2):
                assert inverse(x, p) is None
                checked += 1
        for t in range(3, limit+1, 2):
            h = v2(t**k-1)
            assert h == v2(t-1)+v2(t+1)+s-1
            assert s+2 <= h < 2*k
        assert old_failed > 0
        print("Power, bases, inverse checks, height inconclusive", k, limit//2, checked, old_failed)


def cutoffs():
    # Natural logarithms bounded outward by short decimal rationals.
    log2, log3, log5 = F(".694"), F("1.099"), F("1.610")
    low = F(".693")
    for primes, bits in (((), 47), ((5,), 48), ((3,), 49), ((3, 5), 50)):
        lnq = bits*log2
        if not primes:
            bound = lnq/2+F(".04")
        elif primes == (5,):
            bound = lnq/3+F(2, 3)*(F(".917")+log5/4)+F(5, 171)
        elif primes == (3,):
            bound = lnq/4+3*log3/4+F(1, 38)
        else:
            bound = lnq/6+(F("2.015")+log3/2+log5/4)/3+F(4, 171)
        ceiling = (isqrt(1 << bits)+1)*bound/(2*low)
        assert ceiling < 79*(1 << 21)
        # Evaluate the unrounded analytic upper expression at the next bit.
        c = b = 1.0
        correction = 0.0
        for p in primes:
            c *= 1-1/p
            b *= 1+1/p
            correction += log(p)/(p-1)
        errors = (1+1/15 if len(primes) == 2 else 1)*2/57
        at_next = (bits+1)*log(2)/2+log(2**len(primes)/c)+correction
        estimate = (c*at_next+errors)/b if primes else at_next+.04
        height = sqrt(1 << (bits+1))*estimate/(2*log(2))
        assert height > 80*(1 << 21)
        print("Signs, bits, integer ceiling, next expression", primes, bits,
              int(ceiling)+1, round(height, 1))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checks")
    powers()
    bases()
    cutoffs()
