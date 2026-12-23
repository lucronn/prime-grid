"""Conditional prime ceiling and local-density comparison for scaled thin norms."""
from math import gcd, log2, prod
from time import process_time

import gmpy2
from flint import arb, ctx, fmpz

from grid_order_new_theta36_knownpair import finite_products
from grid_order_new_theta36_thinpair import multiplier, steps, wheel
from grid_strip_holdout import small_primes


TWO = arb(2)
Y = 1 << 20
SCALE = 1 << 96
EXPONENT = 52_600_000
SCALAR_BITS = 82_000_000
MAX_BITS = 1_360_000


def extend(bounds, numerator, denominator):
    lo, hi = bounds
    return lo*numerator//denominator, (hi*numerator+denominator-1)//denominator


def enclose(bounds):
    lo, hi = bounds
    return arb(lo+hi, hi-lo)/(2*SCALE)


def local_model():
    # One product for every fixed local factor times L(1, chi) through Y.
    initial = (SCALE, SCALE)
    gain = (SCALE, SCALE)
    split = []
    budget = iter((755_081+1971, 755_081+108_759, 1_250_000, MAX_BITS))
    limit = next(budget)
    bits = 0.0
    for p in small_primes(2*Y):
        if p <= Y:
            chi = 0 if p == 3 else 1 if p % 3 == 1 else -1
            initial = extend(initial, (p-1)*(p-chi), p*p)
        if p % 3 != 1:
            continue
        if bits+log2(p) > limit:
            # The float nominates a cutoff. Exact integer products certify it.
            value = prod(prod(split[i:i+512]) for i in range(0, len(split), 512))
            assert value < 1 << limit <= p*value
            print("Budget, first excluded split prime, relative gain",
                  limit, p, enclose(gain).str(13))
            if limit == MAX_BITS:
                assert enclose(gain) < arb("1.04237")
                break
            limit = next(budget)
        if p > Y:
            gain = extend(gain, p, p-2)
        split.append(p)
        bits += log2(p)
    else:
        raise AssertionError("Prime range ended before final certified cutoff")
    base = 3*arb(3).sqrt()/arb.pi()/enclose(initial)
    baseline = arb.const_euler().exp()*20*TWO.log()
    bounds = (base*(Y-1)/Y, base*(Y+1)/Y)
    assert arb("1.00015") < bounds[0]/baseline < bounds[1]/baseline < arb("1.00016")
    print("Local constant and ratio to simple model",
          *(a.str(13) for a in (*bounds, bounds[0]/baseline, bounds[1]/baseline)))
    return bounds


def finite():
    power = EXPONENT*arb(3).log()/TWO.log()
    assert 2*(power+SCALAR_BITS+750_000) > 332_192_810
    assert 4+2*(power+SCALAR_BITS+1+MAX_BITS) < 4*power
    x = 1 << 24
    retain, adjust, _ = dict(finite_products())[x]
    product = retain*adjust*3/2*prod(1-arb(1)/p for p in small_primes(19))
    c = sum(arb(1)/j-arb(1)/(j+1) for j in range(1, 3000, 3))
    assert c > arb("0.604")
    for length, minimum in ((81_999_995, 952_485), (70_000_000, 766_045),
                            (40_000_000, 377_131), (4_000_000, 31_523),
                            (1_000_000, 7752), (50_000, 370)):
        d = length//2-1000
        assert d > 0
        missing = (SCALAR_BITS+1-length+MAX_BITS)//24
        correction = product*x/(x+1)*(1-arb(1)/x)**(2*missing)
        main = c*(d*TWO.log()-arb(3000).log())*correction
        error = TWO**(2*d-length)*(1+d*TWO.log())**2
        assert error < TWO**-1900
        rate = 1/main+error
        assert 1/rate > minimum
        print("Length exponent, reciprocal upper-rate bound, 14 tests upper",
              length, (1/rate).str(13), (14*rate).str(12))


def reduced(bounds):
    # The reduced multipliers have no prime factors beyond Y.
    b = [multiplier(i, 7, steps(6)) for i in range(7)]
    assert all(v < Y for v in steps(6))
    e = 67
    power = 3**e
    assert 1+12*(power*wheel(43)*max(b)*30*8192)**2 < power**4
    factors = [p for p in small_primes(Y) if p % 3 == 1]
    labels = set()
    for cutoff in (7, 19, 43):
        r = wheel(cutoff)
        predicted = [arb(0), arb(0)]
        primes = 0
        by_row = [0]*4096
        for v in b:
            assert gcd(r*v, 30) == 1
            scale = 12*(power*r*v)**2
            missed = (SCALE, SCALE)
            for p in factors:
                if (r*v) % p:
                    missed = extend(missed, p-2, p)
            # Bound the sum of 1/log(n) by monotonicity on blocks of 32.
            for j in range(4096, 8192, 32):
                for side, t in enumerate((j+31, j)):
                    n = 1+scale*(30*t+1)**2
                    predicted[side] += 32*bounds[side]*enclose(missed)/arb(n).log()
            for j in range(4096, 8192):
                scalar = r*v*(30*j+1)
                labels.add(scalar)
                n = 1+12*(power*scalar)**2
                z = gmpy2.powmod(5, (n-1)//3, n)
                hit = (z*z+z+1) % n == 0
                assert hit == bool(gmpy2.is_prime(n))
                if j % 257 == 0:
                    assert hit == bool(fmpz(n).is_prime())
                by_row[j-4096] += hit
                primes += hit
        assert sum(by_row) == primes
        print("Wheel, labels, primes, model bounds, batches with hits",
              cutoff, 4096*len(b), primes, *(p.str(10) for p in predicted),
              sum(k > 0 for k in by_row))
    assert len(labels) == 86_016


if __name__ == "__main__":
    ctx.prec = 192
    ctx.threads = 1
    start = process_time()
    model = local_model()
    finite()
    reduced(model)
    print("Single-thread CPU seconds", process_time()-start)
