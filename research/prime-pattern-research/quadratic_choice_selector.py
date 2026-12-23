"""Finite controls and target inequalities for a shortlist with arbitrary errors."""

from fractions import Fraction as Q
from itertools import product
from math import gcd, log, prod
from time import process_time

import numpy as np
from flint import fmpz

from probe import HI, LO
from structure import primes_through


def factors(primes, cutoff):
    return [tuple(p for p, take in zip(primes, mask) if take)
            for mask in product((0, 1), repeat=len(primes))
            if prod(p for p, take in zip(primes, mask) if take) <= cutoff]


def weight(primes):
    return prod(Q(2, p-2) for p in primes)


def selberg_controls():
    transforms = rows = checks = 0
    for a, primes, cutoff in [(511, (17,), 17), (503, (7, 17), 17),
                              (503, (7, 17), 119), (503, (7, 17, 23), 161)]:
        assert gcd(a, prod(primes)) == 1
        period = prod(primes)
        support = factors(primes, cutoff)
        total = sum(map(weight, support))
        points = np.arange(period)
        terms = {}
        for p in primes:
            bad = (a*a-2*(8*points)**2) % p == 0
            assert bad.sum()*p == 2*period
            terms[p] = np.where(bad, 1., -2/(p-2))
        values = sum((-1)**len(d)*prod(terms[p] for p in d) for d in support)
        square = (values/float(total))**2
        spectrum = np.fft.fft(square)/period
        assert abs(spectrum[0]-float(1/total)) < 1e-12
        for h in range(1, period):
            denom = period//gcd(period, h)
            ps = [p for p in primes if denom % p == 0]
            bound = 3**len(ps)*weight(ps)/total if denom <= cutoff**2 else 0
            assert abs(spectrum[h]) <= float(bound)+1e-12
            transforms += 1
        for stride in (1, 16):
            i, j = np.indices((3, 3))
            beta = 1+i+stride*j
            n = a*a-2*(8*beta)**2
            assert n.min() > cutoff
            labels = np.array([fmpz(int(t)).is_prime() for t in n.flat]).reshape(n.shape)
            major = square[beta % period]
            assert np.all(labels <= major+1e-12)
            osc = major-float(1/total)
            operator = np.linalg.norm(osc, ord=2)/9**.5
            frequency = (1+min(period, cutoff**2)**2/3)*max(abs(spectrum[1:]))
            assert operator <= frequency+1e-12
            for mask in product((0, 1), repeat=9):
                trial = np.array(mask).reshape((3, 3))
                rank = np.linalg.matrix_rank(trial)
                err = operator*(rank*trial.mean())**.5
                assert (labels*trial).mean() <= trial.mean()/float(total)+err+1e-10
                checks += 1
            rows += 1
    print("Fourier coefficients, rectangles, binary masks", transforms, rows, checks)


def delay_controls():
    ps = [p for p in primes_through(127) if p % 8 in (1, 7)]
    entries = [(prod(d), float(weight(d))) for d in factors(ps, 512)]
    tested = 0
    for x in range(1, 513):
        terms = [(d, w) for d, w in entries if d <= x]
        lhs = log(x)*sum(w for d, w in terms)
        integral = sum(w*log(x/d) for d, w in terms)
        prime_sum = lower = 0.
        for p in ps:
            if p > x:
                break
            free = sum(w for d, w in terms if d*p <= x and d % p)
            full = sum(w for d, w in terms if d*p <= x)
            prime_sum += 2*log(p)*free/(p-2)
            lower += 2*log(p)*full/p
        assert abs(lhs-integral-prime_sum) < 1e-10
        assert lhs >= integral+lower-1e-10
        tested += 1
    print("Logarithmic identities and lower bounds", tested)


def target():
    k = 43_250_000
    assert 4*HI < 3
    assert (11+60)/Q(623, 1000)+7 < 125
    assert 2*166_096_417*HI < 2**28
    # log(13/5)>0.95 by the atanh series at 4/9.
    assert sum(2*Q(4, 9)**i/i for i in (1, 3, 5)) > Q(95, 100)
    z = Q(3, 5)
    diagonal = z*z/4-z**3/6+z**4/32
    assert diagonal == Q(5805, 100000)
    for guesses, b, y in ((1, 6_950_000, 18_100_000), (9, 600_000, 21_300_000),
                          (12, 440_000, 21_300_000)):
        assert 2*y < 2**26 and 2*y > k//2
        high = 3+2*y-k+Q(6*y, b)
        assert high+26 < -b
        u = y*LO/(b*HI+2001)
        bound = (1+u)/2
        if guesses == 1:
            assert u > Q(13, 5)
            bound = 1+Q(95, 100)+diagonal
        # Per-slot operator < 2^(5-b)/G, r <= 2^(2b-100), sqrt(R)=2^12.
        assert guesses <= 16
        err = Q(1, 2**31)
        cap = ((guesses+err)/bound+Q(1, 2**100))/Q(99996, 100000)
        coarse = guesses*Q(171, 100)*b*HI/(Q(3115, 10000)*y*LO-1)
        assert cap < Q(1, 2) < coarse
        print("Guesses, rank bits, u floor, G floor, conditional cap, coarse comparison",
              guesses, 2*b-100, float(u), float(bound), float(cap), float(coarse))


if __name__ == "__main__":
    start = process_time()
    target()
    delay_controls()
    selberg_controls()
    print("CPU", process_time()-start)
