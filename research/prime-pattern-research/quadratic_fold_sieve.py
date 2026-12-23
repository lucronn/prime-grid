"""Finite progression and square-part bounds for a fixed first coordinate."""

from fractions import Fraction as Q
from math import ceil, factorial, gcd, log, prod
from time import process_time

import numpy as np

from cycle_bit import SQUARE_SECONDS
from probe import HI, LO
from quadratic_single_bounds import B, LIVE, M, N, V_BITS
from quadratic_spectrum_bounds import split_quotients
from quadratic_support import exp_interval
from structure import primes_through


def prime_tail(limit):
    primes = primes_through(53)[1:]
    assert len(primes) == 15
    density = prod(Q(p-1, p) for p in primes)
    return density/(2*(limit-1))+Q(2**(len(primes)+2), limit**2-1)


def secants():
    limit = 2**28
    split, _ = split_quotients(28)
    number = split[limit][0]-split[B][0]
    assert number == 6_283_258
    reciprocal = Q(0)
    mass = prime_tail(limit)
    for j in range(1, 8):
        low, high = limit//(j+1), limit//j
        count = split[high][0]-split[low][0]
        total = split[high][1]-split[low][1]
        lower_weight = Q(high*count-total, high-low)
        upper_weight = count-lower_weight
        assert min(lower_weight, upper_weight) >= 0
        reciprocal += lower_weight/low+upper_weight/high
        mass += 2*lower_weight/(low**2-1)+2*upper_weight/(high**2-1)
    assert mass < prime_tail(B)
    print("Split prime count, reciprocal secant, progression and secant masses",
          number, float(reciprocal), float(prime_tail(B)), float(mass))
    return number, reciprocal, mass


def progression_caps(number, reciprocal):
    scale = 10**12
    product_one = exp_interval(Q(853_520_605_535, scale)+Q(84, 10**6))[1]
    product_seven = exp_interval(Q(1_200_046_635_626, scale)+Q(84, 10**6))[1]
    base = Q(1234, 1000)*product_one*product_seven
    max_step = N-M//2-55-24_100_000+1
    assert max_step == 86_630_893
    assert (1+N//25)**64 < 2**1472
    assert Q(N//25, B) < Q(1, 5)
    assert Q(1, 5**64*factorial(64)) < Q(1, 2**400)
    baseline = Q(134_042_580, 10**15)
    path = (2*N-2)*SQUARE_SECONDS+Q(2*N-M-1, 1000)
    reserve = 75*86400+Q(LIVE, 1000)
    caps = {}
    for bits, milestone in ((86_500_000, 10), (85_000_000, 10), (76_000_000, 10),
                            (8_000_000, 100), (800_000, 1000), (82_000, 10_000),
                            (10_000, 111_000)):
        cutoff = bits//2-1000
        assert 1+cutoff*HI < 2**25
        assert 1472+2*cutoff+50-bits < -470
        remaining = (N+max_step-bits)//25-number
        assert remaining > 0
        upper = reciprocal+Q(remaining, 2**28)
        overhead = base*exp_interval(2*upper*B/(B-1))[1]
        normalization = (Q(623, 2000)*cutoff*LO-1)/overhead
        cap = 1/normalization+Q(1, 2**390)
        assert cap < milestone*baseline
        tests = ceil(Q(1, 2)/cap)
        years = ((tests+1)*path+reserve)/(365*86400)
        print("Free bits, split reciprocal, prime cap, multiple, tests, T4-years",
              bits, float(upper), float(cap), float(cap/baseline), tests, float(years))
        caps[bits] = cap
    return caps


def inverse_square_checks():
    phases = intervals = 0
    for h in (4, 8, 12, 20, 28):
        modulus = h*h
        odd_count = int(h not in (4, 8))
        roots = np.exp(2j*np.pi*np.arange(modulus)/modulus)
        units = [a for a in range(h) if gcd(a, h) == 1]
        full = np.array([x for x in range(modulus) if gcd(x, h) == 1])
        for a in (1, h-1):
            graph = np.array([a*a*pow(int(x), -2, modulus) % modulus for x in full])
            for u in range(h):
                for v in range(h):
                    allowed = [x for x in units if (u*x**3-2*v*a*a) % h == 0]
                    assert len(allowed) <= 2*3**odd_count*gcd(u, v, h)
                    exact = h*sum(roots[(u*x+v*a*a*pow(x, -2, modulus)) % modulus]
                                  for x in allowed)
                    direct = roots[(u*full+v*graph) % modulus].sum()
                    assert abs(direct-exact) < 1e-8
                    phases += 1
            for step in (-11, -1, 1, 11):
                assert gcd(step, modulus) == 1
                for length in (3, modulus//2+1, 2*modulus+7):
                    xs = (5+step*np.arange(length)) % modulus
                    ys = (9+step*np.arange(length+1)) % modulus
                    left = np.bincount(xs, minlength=modulus)
                    right = np.bincount(ys, minlength=modulus)
                    actual = int(left[full] @ right[graph])
                    brute = sum(int(right[a*a*pow(int(x), -2, modulus) % modulus])
                                for x in xs if gcd(int(x), h) == 1)
                    assert actual == brute
                    for values in (left, right):
                        spectrum = np.fft.fft(values)/modulus
                        for d in range(1, h+1):
                            if h % d == 0:
                                assert abs(spectrum[d::d]).sum() <= (1+log(modulus))/d
                    intervals += 1
    print("Complete sums and progression rectangles", phases, intervals)


def local_checks():
    checked = 0
    for p in primes_through(61)[1:]:
        if p % 8 in (3, 5):
            if p < 11:
                continue
            squares = {j*j % p for j in range(p)}
            valid = sum((1-r*w*w)*pow(2, -1, p) % p in squares
                        for r in range(p) for w in range(p))
            assert 5*valid < 3*p*p
            continue
        for a in (0, 1, p-1):
            for step in (1, 2, p):
                for start in range(p):
                    roots = sum((a*a-2*(start+step*i)**2) % p == 0 for i in range(p))
                    if step == p:
                        assert roots in (0, p)
                    elif not a:
                        assert roots == 1
                    else:
                        assert roots == 2
                    checked += 1
        assert sum((1-2*i*i) % (p*p) == 0 for i in range(p*p)) == 2
    # Small exact CRT average of a gcd mask and disjoint quadratic restrictions.
    period = 7*17*23
    for step in (1, 7, 17, 23, 7*17):
        for start in range(7):
            kept = hits = 0
            for j in range(period):
                b = start+step*j
                if gcd(b, 7) != 1:
                    continue
                kept += 1
                hits += gcd(49-2*b*b, 17*23) == 1
            if kept:
                expected = prod(Q(p-2, p) if step % p else int((49-2*start*start) % p != 0)
                                for p in (17, 23))
                assert Q(hits, kept) == expected
    print("Gcd and quadratic root checks", checked, 35)


def tail_certificate():
    # The odd prime power level is squarefree, with a separate high dyadic power.
    log_h = M//2+25_000_000
    assert V_BITS == 85_730_891 and log_h == 80_365_475
    assert 1+2*log_h*HI < 2**27
    assert len([q for q in primes_through(25000) if q >= 11 and q % 8 in (3, 5)]) >= 1024
    assert Q(3, 5)**1024 < Q(1, 2**754)
    assert M//2+1 < 2**26
    errors = 1+log_h+3*1_031_727+26+741+51_200+28
    assert errors < 83_513_000 < V_BITS-2_200_000
    assert N-2*(M//2+18_900_000) == 17_565_472
    assert 3*17_565_472+1_031_727+3 < 54_000_000
    assert V_BITS-54_000_000 > 300
    assert (Q(25, 24*2**96)+Q(1, 2**271)+Q(1, 2**300))*LIVE*Q(5, 4) < Q(1, 2**70)
    print("Graph error exponent, large-square allowance", errors, "2^-70")


def prices():
    number, reciprocal, mass = secants()
    caps = progression_caps(number, reciprocal)
    assert N-M//2-24_228_000-56-200 > 86_500_000
    # The small progression numerator and the original gcd denominator use the same factors.
    cap = caps[86_500_000]
    loss = LIVE*cap*(1+Q(1, 2**100))*mass/(1-mass)+Q(1, 2**70)
    assert loss < Q(316453, 10**13)
    base = Q(47, 80)-loss-Q(1, 2**100)
    stream = base-Q(100004*LIVE, 100000*160_000_000)
    print("One-bit false loss, all and streamed conditional success", float(loss), float(base), float(stream))


if __name__ == "__main__":
    start = process_time()
    inverse_square_checks()
    local_checks()
    tail_certificate()
    prices()
    print("Sieve control CPU", process_time()-start)

