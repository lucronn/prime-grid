"""Scalar recognition of M521 norm-grid primes by a bounded rational descent."""
from fractions import Fraction
from math import gcd
from time import process_time

from flint import ctx, fmpz

from grid_reuse_construct import EXPONENT, FIRST, P, S, STOP, STRIDE, check, produce
from grid_strip_holdout import small_primes

M = 159_460
J = 683


def bounds():
    assert S == 521 and P == 2**521-1
    ll = 4
    for _ in range(S-2):
        ll = (ll*ll-2) % P
    assert ll == 0 and fmpz(S).is_prime()
    assert 2**43 < FIRST*STRIDE < (STOP-1)*STRIDE < 2**44
    h = 2*EXPONENT - 3*M
    d = M-h
    assert (h, d) == (159_226, 234) and h % 3 and J < P
    # D > 2^(520d−88), D−3 > 2^(520d−89), K < 2^(521h+88).
    assert 520*d-89 > 2
    assert J*(520*d-89) > (J-1)*88+521*h+88
    assert 520*d-88 > (2*J-1)*88
    assert P*P == ((2**520-1) << 522) + 1
    # Operation counts for the chain 1,2,4,8,...,512,520,521.
    pair_cost = 519+10+522+1
    single_cost = 520+11
    preparation = (2*EXPONENT-M)//2*pair_cost+174
    verify = (M-2)//2*pair_cost+2*single_cost
    assert (preparation, verify) == (251_504_970, 83_875_970)
    print("h, d, J, scalar products, EC-loop ratio", h, d, J, preparation, verify,
          8*S*EXPONENT/(preparation+verify))
    print("Reference years", (preparation+verify)*9_225_778*0.006689922/(365*86400))


def admissible(p, e, m, k):
    """Check the sufficient descent inequalities exactly on reduced instances."""
    h = 2*e-3*m
    if not (0 < h < m and h % 3 and k % p):
        return False
    b = k*k
    ratio = Fraction(p**(m-h), b)
    if ratio <= 4:
        return False
    for j in range(1, min(p, e+1)):
        if ratio <= b**(2*j-1):
            return False
        if (ratio-3)**j >= p**h*b**j:
            return True
    return False


def small_splits():
    labels = pairs = 0
    for p in small_primes(47):
        if p == 2:
            continue
        for e, m in ((5, 3), (8, 5), (11, 7)):
            for k in range(2, 13, 2):
                if not admissible(p, e, m, k) or k*p**(e-m) > 80_000:
                    continue
                step = p**m
                n = 1+k*k*p**(2*e)
                labels += 1
                for a in range(1, k*p**(e-m)+1):
                    assert n % (1+a*step)
                    pairs += 1
    print("Small labels, prospective splits", labels, pairs)

    # Removing 3∤h supplies an actual split with rational, nonintegral D.
    p = 2**61-1
    e, m, k = 9, 5, 8
    h = 2*e-3*m
    assert h == 3 and not admissible(p, e, m, k)
    step = p**m
    n = 1+k*k*p**(2*e)
    a = 4*p
    b = a*a*step-a
    assert (1+a*step)*(1+b*step) == n
    assert Fraction(p**(m-h), k*k).denominator == 64
    assert (a+b)//step == a*a and a**3 == k*k*p**h


def rational_controls():
    """Reverse the two terminal cases with nonintegral recurrence coefficients."""
    cases = fractional = 0
    for b in (4, 16, 25):
        ratio = Fraction(127**3, b)
        for value in range(1, 6):
            for x, y, t in ((Fraction(value**3), 0, value**2),
                            (Fraction(value*b), value*b, int(ratio*(value*b)**2))):
                scalar = ratio*t*t-2
                left, right = x, -y
                for j in range(1, 9):
                    left, right = scalar*left-right, left
                    assert left > right > 0
                    assert left**2+right**2-scalar*left*right == t**3
                    a, c = left, right
                    while c > 0:
                        a, c = c, scalar*c-a
                    assert (a, c) == (x, -y)
                    fractional += left.denominator != 1
                    cases += 1
    assert fractional > 0
    print("Rational recurrences, nonintegral pairs", cases, fractional)


def m521_power(x, n, pair):
    """Apply the M521 power once or twice using repunits of lengths 520 and 521."""
    a = x
    prefix = 1
    for _ in range(9):
        a = pow(a, 1 << prefix, n)*a % n
        prefix *= 2
        if prefix == 8:
            short = a
    a = pow(a, 256, n)*short % n
    if pair:
        return pow(a, 1 << 522, n)*x % n
    return a*a*x % n


def iterated_power(value, n, p, count):
    if p != P:
        return pow(value, p**count, n)
    for _ in range(count//2):
        value = m521_power(value, n, True)
    if count % 2:
        value = m521_power(value, n, False)
    return value


def recognize(n, p, e, m, k, seed):
    """Supply one scalar checkpoint and check full P^m order, with no gcd."""
    y = iterated_power(pow(seed, k*k, n), n, p, 2*e-m)
    z = iterated_power(y, n, p, m-1)
    last = iterated_power(z, n, p, 1)
    return z != 1 and last == 1, y, z, last


def comparisons():
    labels = primes = passed = retries = 0
    for s in (7, 13, 17, 19, 31):
        p = 2**s-1
        assert fmpz(p).is_prime()
        for e, m in ((5, 3), (8, 5), (11, 7), (14, 9), (17, 11)):
            for k in range(4, 405, 4):
                if not admissible(p, e, m, k):
                    continue
                n = 1+(k*p**e)**2
                prime = bool(fmpz(n).is_prime())
                labels += 1
                primes += prime
                for seed in range(2, 11):
                    ok, _, z, last = recognize(n, p, e, m, k, seed)
                    assert z == pow(seed, (n-1)//p, n)
                    assert last == pow(seed, n-1, n)
                    if ok:
                        assert prime
                        passed += 1
                        retries += seed-2
                        break
                    if not prime:
                        break
    assert (labels, primes, passed, retries) == (1993, 24, 24, 1)
    print("Reduced labels, primes, certified, retries", labels, primes, passed, retries)


def timing():
    # Three labels at the actual P, including the first prime found in a short sweep.
    e, m = 5, 3
    scalar = elliptic = 0
    for k in (9840, 9860, 9880):
        assert admissible(P, e, m, k)
        n = 1+(k*P**e)**2
        start = process_time()
        accepted, y, z, last = recognize(n, P, e, m, k, 2)
        scalar += process_time()-start
        assert y == pow(2, k*k*P**7, n) and z == pow(2, (n-1)//P, n)
        assert last == pow(2, n-1, n)
        assert accepted == (k == 9860)
        if accepted:
            assert gcd(z-1, n) == 1 and P**(4*e) > n
        else:
            assert last != 1
        start = process_time()
        assert check(n, S, e, produce(n, k, 9)) == accepted
        elliptic += process_time()-start
        print("k, bits, accepted", k, n.bit_length(), accepted)
    print("CPU seconds scalar, elliptic, ratio", scalar, elliptic, elliptic/scalar)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = process_time()
    bounds()
    small_splits()
    rational_controls()
    comparisons()
    timing()
    print("CPU seconds", process_time()-start)
