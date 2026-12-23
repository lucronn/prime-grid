"""Verify the signed power-of-two divisor exclusion and two constructions."""
from math import gcd, isqrt
from time import process_time

from flint import arb, ctx, fmpz, nmod_poly

from grid_seven_record import RECORD


def divisors(n):
    values = [1]
    for q, multiplicity in fmpz(n).factor():
        values = [d*int(q)**i for d in values for i in range(multiplicity+1)]
    return values


def small_divisors():
    totals = [0, 0]
    for p in range(5, 14, 2):
        modulus = (1 << p)-1
        positive = {1 << i for i in range(p)}
        signed = positive | {modulus-r for r in positive}
        for c in (0, 3):
            maximum = modulus//16 if c == 0 else modulus//2
            for a in range(1, maximum+1):
                n = a*modulus**2+c*modulus+1
                if n % 2 == 0:
                    continue
                excluded = signed if 16*a < modulus else positive
                totals[0] += 1
                for d in divisors(n):
                    if 1 < d < n:
                        assert d % modulus not in excluded
                        totals[1] += 1
    print("Odd inputs, proper nonunit divisors", *totals)


def sparse_checks():
    """Factor reduced cubic examples and check both substitution remainders."""
    count = 0
    for p in range(13, 24, 2):
        power = 1 << p
        modulus = power-1
        excluded = {sign*(1 << i) % modulus for i in range(p) for sign in (-1, 1)}
        for j in range(-19, 20):
            n = 64*power**3-63*(1+2*j*modulus)**2
            for d in divisors(n):
                if 1 < d < n:
                    assert d % modulus not in excluded
                    count += 1
    # The small-exponent exception 2015 is P-32 at p=11.
    assert (64*(1 << 33)-63*(1+34*2047)**2) % 2015 == 0
    print("Cubic proper nonunit divisors", count)

    p = 389
    power = 1 << p
    modulus = power-1
    for j in (-19, -6, 0, 7, 19):
        n = 64*power**3-63*(1+2*j*modulus)**2
        for i in (1, 17, 49, 50, 194):
            r = 1 << i
            s = power//r
            for sign in (-1, 1):
                for t in (1, 3, 513):
                    left = t*modulus+sign*r
                    value = 64*(t-sign*r)**3-63*t*(t-2*sign*j*r)**2
                    assert (t**3*n-value) % left == 0 and value % 2
                    right = t*modulus+sign*s
                    a = r*t+sign
                    value = 64*(r*t)**3-63*a*(a-2*sign*j)**2
                    assert (a**3*n-value) % right == 0 and value % 2


def factor_certificates():
    """Build degree-26 examples from known roots for the scaled prime P=8191."""
    p = 13
    modulus = (1 << p)-1
    assert fmpz(modulus).is_prime()
    for a, c in ((22, 0), (7, 3)):
        n = a*modulus**2+c*modulus+1
        root = pow(3, (n-1)//modulus, n)
        x = nmod_poly([0, 1], n)
        factor = nmod_poly([1], n)
        for j in range(1, 2*p+1):
            factor *= x-pow(root, j, n)
        assert factor.degree() == 2*p and factor[2*p] == 1
        assert gcd(int(factor[0])*int(factor(1)), n) == 1
        assert x.pow_mod(1 << p, factor) == x
        assert fmpz(n).is_prime()
        print("Scaled certificate N, first root", n, root)


def edge_checks():
    """Exercise the full offset range at its ends on a smaller Mersenne prime."""
    p = 89
    power = 1 << p
    modulus = power-1
    top = isqrt(power//7)
    top -= (top-3) % 6
    assert 7*top*top < power < 7*(top+6)**2
    for j in (1, 2, 1 << 26, (1 << 27)-1, 1 << 27):
        t = top-6*j
        a = power+2-7*t*t
        n = a*modulus**2+3*modulus+1
        assert t > 0 and t % 6 == 3
        assert n == power**3-7*(t*modulus)**2
        assert n % 24 == 17
        assert (1 << 8)*power < a*a < (1 << 64)*power
        assert 16*a < modulus
        assert 1 << (5*p+6) < n*n < 1 << (5*p+66)

    # For p >= 89, sqrt(2^p/7) is already more than twice the largest gap.
    assert 7*(12*((1 << 27)+1))**2 < power
    assert 2+12*arb(7).sqrt()*((1 << 27)+1) < 1 << 32
    assert RECORD > 89 and RECORD % 2 == 1
    logs = [(5*arb(RECORD)/2+extra)*arb(2).log()/arb(10).log() for extra in (3, 33)]
    assert 102560800 < logs[0] < logs[1] < 102560810
    print("Prize digit range", 102560801, 102560810)

    shift = 59633129
    largest = 3*((1 << 26)-1)+2
    assert shift+largest.bit_length()+4 < RECORD
    lower_log = (2*RECORD+shift+1)*arb(2).log()/arb(10).log()
    assert lower_log + 2*(1-arb(2)**-100).log()/arb(10).log() > 100000000


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    ctx.prec = 100
    start = process_time()
    small_divisors()
    sparse_checks()
    factor_certificates()
    edge_checks()
    print("CPU seconds", round(process_time()-start, 3))
