"""Small certified prime, automatic sieve, two-scale lower digit guard."""

from collections import Counter
from fractions import Fraction as F
from math import ceil, gcd, isqrt, prod
from time import process_time

from flint import fmpz

from quadratic_line_radius_strip_anchored import labels, marker, symbol
from quadratic_line_radius_strip_crossing_lift import lift
from quadratic_line_radius_strip_cubic_proof import log_bounds
from structure import primes_through


def pivot():
    step = 4*3**1000*5*7*43
    small = primes_through(8192)
    count = 0
    start = process_time()
    for h in range(1, 4096, 2):
        p = 1+h*step
        if any(p % q == 0 for q in small):
            continue
        count += 1
        t = pow(fmpz(2), (p-1)//3, fmpz(p))
        if t**3 % p != 1 or gcd(int(t)-1, p) != 1:
            continue
        tested = process_time()
        assert p % 24 == 13 and p % 81 == p % 43 == 1
        assert p < 3**2000 and (p-1) % 3**1000 == 0
        other = pow(2, (p-1)//3, p)
        assert other == int(t) and pow(other, 3, p) == 1 and gcd(other-1, p) == 1
        print("Auxiliary h, inputs, powered, p bits", h, (h+1)//2, count, p.bit_length())
        print("Search and independent check CPU ms", 1000*(tested-start),
              1000*(process_time()-tested))
        return p
    raise ValueError("no witness in the prescribed interval")


def progression(p):
    start = process_time()
    primes = primes_through(1024)[2:]
    v, modulus = 1, 24
    for q in primes:
        if q == 43:
            a = lift(10, q, 9, lambda t: p+3*t*t, lambda t: 6*t)
            if (p+3*a*a) % q**10 == 0:
                a += q**9
            m = q**10
        else:
            a = next(t for t in range(q) if symbol(3*p+9*t*t, q) == -1)
            m = q
        v += modulus*((a-v)*pow(modulus, -1, m) % m)
        modulus *= m
    base = p+3*v*v
    assert modulus == 24*prod(primes)*43**9 and 0 < v < modulus < p//2
    assert v % 24 == 1 and v % 7 == 0 and v % 43
    assert base % 43**9 == 0 and base % 43**10
    assert base % 24 == 16
    built = process_time()
    tests = 0
    for q in primes:
        for t in range(q):
            assert ((base-3*t*t) % q == 0) == (q == 43 and t == 0)
            tests += 1
    print("Wheel primes, modulus bits, v bits, base bits, local controls",
          len(primes), modulus.bit_length(), v.bit_length(), base.bit_length(), tests)
    print("Build and local controls CPU ms", 1000*(built-start),
          1000*(process_time()-built))
    return v, modulus


def binary_log(n):
    # Round the mantissa outwards before applying the rational log enclosure.
    bits = n.bit_length()-1
    mantissa = n >> (bits-64)
    lo, hi = log_bounds(F(2))
    lower = bits+log_bounds(F(mantissa, 2**64))[0]/hi
    upper = bits+log_bounds(F(mantissa+1, 2**64))[1]/lo
    return lower, upper


def prices(p, v, modulus):
    lo2, hi2 = log_bounds(F(2))
    lo54, hi54 = log_bounds(F(5, 4))
    log10 = 3+lo54/hi2, 3+hi54/lo2
    threshold = 99_999_999*log10[0], 99_999_999*log10[1]
    lo, hi = binary_log(p)
    # This covers all positive representatives up to p/2 selected by this CRT.
    vhigh = v+((p//2-v)//modulus)*modulus
    assert vhigh < p//2
    count = (vhigh-v)//modulus+1
    base_lo = binary_log(p+3*v*v)[0]
    base_hi = binary_log(p+3*vhigh*vhigh)[1]
    e = ceil((2*threshold[1]+2*hi-base_lo)/(2*lo))
    assert 2*e*lo+base_lo > 2*threshold[1]+2*hi
    print("CRT choices bit length, first exponent", count.bit_length(), e)
    for j in (e, e+1):
        lower = 2*j*lo+base_lo
        upper = 2*j*hi+base_hi
        print("e, center bit enclosure, digit enclosure", j,
              int(lower), ceil(upper), int(lower/log10[1])+1, ceil(upper/log10[0]))
        assert upper < 2*lower
        assert lower/2-9 > 332_192_800
    assert int(threshold[0]) == 332_192_806
    upper = 2*(e+1)*hi+base_hi
    # 3^a cubed must exceed N. N ≡ 1 mod 3^a has two simple parameter lifts.
    min3, max3 = log_bounds(F(3))
    exponent = ceil(upper*hi2/(3*min3))
    print("Sufficient ternary exponent and in-range log supply floor",
          exponent, int((2*e*lo+base_lo)/2-10-exponent*max3/lo2))
    assert (2*e*lo+base_lo)/2-10-exponent*max3/lo2 > 110_720_000
    print("Linear width scenario, proof+replay days at twice width",
          4*90.2289, 4*101.9671)
    return e


def last(total):
    u = isqrt((total-1)//3)
    if u % 2 == 0:
        u -= 1
    return u, total-3*u*u


def guard_checks():
    stats = Counter()
    failure = None
    for total in range(16, 8193, 24):
        u, small = last(total)
        assert (u, small) == min(labels(total), key=lambda t: t[1])
        for p in (5, 7, 13):
            second = total*p*p
            scaled = [(w, n) for w, n in labels(second) if w % p]
            least = min(n for w, n in scaled)
            for threshold in range(1, 33):
                if total < (p*threshold)**2:
                    if small < threshold and least < threshold and failure is None:
                        failure = total, p, threshold, small, least
                    continue
                switch = small < threshold
                assert (least if switch else small) >= threshold
                stats["checks"] += 1
                stats["second"] += switch
                stats["ties"] += small == threshold
                stats["failure retaining p"] += switch and last(second)[1] < threshold
    for p in (5, 7, 13, 37):
        threshold = 14*p*p
        u = 2*p*threshold+1
        total = 3*u*u+13
        assert total > (p*threshold)**2 and total % 24 == 16
        assert last(total) == (u, 13)
        assert last(total*p*p) == (p*u, 13*p*p)
        assert 13*p*p < threshold <= total*p*p-3*(p*u-2)**2
        stats["planted failures retaining p"] += 1
    assert failure is not None and stats["second"]
    print("Threshold checks", dict(stats), "unguarded failure", failure)


def direct():
    stats = Counter()
    for p in (13, 37, 61):
        for v in range(1, p//2+1, 2):
            if v % 3 == 0:
                continue
            base = p+3*v*v
            for e in (1, 2) if p <= 37 else (1,):
                total = p**(2*e)*base
                full = 0
                for u, n in labels(total):
                    if u % p == 0:
                        continue
                    bit = marker(n)
                    full ^= bit
                    stats["primitive"] += 1
                    if bit:
                        stats["marked"] += 1
                        stats["composite"] += not fmpz(n).is_prime()
                assert full == 1
                stats["rows"] += 1
    for p in (13, 37, 61, 109, 157, 181):
        for v in range(1, p, 2):
            base = p+3*v*v
            if base % 43:
                continue
            total = p*p*base
            for u, n in labels(total):
                if u % p and u % 43 == 0:
                    assert n % 43 == 0
                    if base % (43*43):
                        assert marker(n) == 0
                    stats["43-slice"] += 1
    assert stats["43-slice"]
    print("Primitive controls", dict(stats))


if __name__ == "__main__":
    guard_checks()
    direct()
    prime = pivot()
    offset, period = progression(prime)
    prices(prime, offset, period)
