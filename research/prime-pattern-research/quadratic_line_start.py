"""A real-norm line with a wheel on its parameter. No full-size target integers."""

from collections import Counter
from fractions import Fraction as Q
from math import ceil, gcd, log, log1p, prod
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from character import jacobi
from cycle_bit import SQUARE_SECONDS
from quadratic_single_bounds import B, M, N, prime_segments
from quadratic_small_gram import modular_powers
from structure import primes_through

K_BITS = 83_048_208
H_BITS = M//2


def data(k):
    return 2*k*k-1, 2*(k+1)**2-1, k*k+(k+1)**2


def root_check():
    counts = Counter()
    for p in primes_through(127)[1:]:
        for k in range(p):
            a, den, r = data(k)
            full = p % 16 in (1, 15)
            expected = 4*full
            if a % p == 0:
                expected = 2*full
                counts["A"] += 1
            elif den % p == 0:
                expected = 1+2*full
                counts["D"] += 1
            roots = 0
            for c in range(p):
                d = r-c*c
                n = a*a-2*d*d
                assert n == -den*den+4*r*c*c-2*c**4
                if n % p == 0:
                    roots += 1
                    forced = (a % p == d % p == 0) or (den % p == c == 0)
                    assert forced == ((c*d) % p == 0)
                    if forced:
                        assert n % (p*p) == 0
                        counts["double"] += 1
                counts["residues"] += 1
            assert roots == expected
            if a % p and den % p:
                x = Q(1, p)
                split = p % 8 in (1, 7)
                ratio = (1-roots*x)*(1+x if split else 1-x)/(1-x)
                if full:
                    assert ratio == (1-x)**2*((1-4*x)*(1+x)/(1-x)**3)
                elif split:
                    assert ratio == (1+x)**2/(1-x*x)
                else:
                    assert ratio == (1+x*x)/(1+x*x)
                counts["generic"] += 1
    print("Local checks", dict(counts))


def small():
    counts = Counter()
    wheel = prod(primes_through(31)[1:])
    for e in range(8, 18):
        k, h = 2**e, e-6
        a, den, r = data(k)
        selected = {}
        for p in primes_through(31)[1:]:
            roots = {c for c in range(p) if (a*a-2*(r-c*c)**2) % p == 0}
            if roots:
                selected[p] = next(c for c in range(5) if c % p not in roots)
        for b in range(-k//4, -k//8):
            c = b-k
            d = r-c*c
            n = a*a-2*d*d
            assert 2*k**4 < n < 4*k**4
            exact = (d & -d) == 2**h
            assert exact == (h >= 3 and b % 2**h in (2**(h-1)-1, 2**(h-1)+1))
            counts["points"] += 1
            if all(c % p == choice for p, choice in selected.items()):
                assert gcd(n, wheel) == 1
                counts["one wheel class"] += 1
            if not exact:
                continue
            counts["dyadic"] += 1
            if gcd(wheel, n) > 1:
                continue
            counts["screened"] += 1
            if gcd(a, d) > 1:
                assert not fmpz(n).is_prime()
                continue
            t = -a*pow(d, -1, n) % n
            u, v = 2*k+1+t*b, b+(t-1)*(k+1)
            assert (t*t-2) % n == (u*u-(2+t)*v*v) % n == 0
            assert (gcd(v, n) == 1) == (gcd(c, den) == 1)
            if gcd(c, den) > 1:
                assert not fmpz(n).is_prime()
                counts["primitive rejects"] += 1
                continue
            theta = -u*pow(v, -1, n) % n
            assert (theta*theta-2-t) % n == 0
            assert all(int(p) % 16 in (1, 15) for p, _ in fmpz(n).factor())
            assert [jacobi(x % n, n) for x in (t, 1+t, -1-t, 2+theta, 2-theta)] == [
                -1, -1, -1, 1, 1]
            counts["prime" if fmpz(n).is_prime() else "composite"] += 1
    print("Small line controls", dict(counts))


def l_value():
    t = arb(2).sqrt()
    u = 1+t+(4+2*t).sqrt()
    v = t-1+(4-2*t).sqrt()
    value = (u.log()**2+v.log()**2)/4
    # Character values 1, i, -i, -1, -1, -i, i, 1 on the odd residues.
    a = np.arange(1, 65537, 2)
    coeff = np.array([1, 1j, -1j, -1, -1, -1j, 1j, 1])
    partial = np.sum(coeff[(a % 16)//2]/a)
    assert abs(float(value)-abs(partial)**2) < 8/65536
    return value


def log_product(primes):
    """Log of the product of |1-chi(p)/p|², with projected interval error."""
    split = (primes % 16 == 1) | (primes % 16 == 15)
    inert = (primes % 16 == 7) | (primes % 16 == 9)
    sign = inert.astype(np.int64)-split
    small = np.searchsorted(primes, 65536)
    result = arb(0)
    for p, s in zip(primes[:small], sign[:small]):
        x = arb(1)/int(p)
        result += (1+2*int(s)*x+x*x).log()
    # The neglected terms after 1/p² sum to less than 1/65535² over all segments.
    ps, signs = primes[small:], sign[small:]
    scale = 10**17
    first = int(np.sum(2*signs*(scale//ps)))
    second = int(np.sum((1-2*signs**2)*(scale//(ps*ps))))
    return result+arb(first+second)/scale


def target_wheel():
    total = count = width = 0
    exceptions = []
    log_tail = arb(0)
    for ps in prime_segments(25):
        total += len(ps)
        k = modular_powers(np.full_like(ps, 2), K_BITS, ps)
        a, den, r = data(k)
        assert np.all(a % ps)
        full = (ps % 16 == 1) | (ps % 16 == 15)
        merged = den % ps == 0
        live = ps[full | merged]
        count += len(live)
        width += int(np.searchsorted(1 << np.arange(1, 26), live).sum())+len(live)
        # c=0 avoids every root except at D. Test alternatives with scalar arithmetic.
        for idx in np.flatnonzero(merged):
            p = int(ps[idx])
            assert p % 16 in (1, 7)
            a0, d0, r0 = data(pow(2, K_BITS, p))
            assert d0 % p == 0
            choice = next(c for c in range(1, 5) if (a0*a0-2*(r0-c*c)**2) % p)
            exceptions.append((p, choice))
        log_tail += log_product(ps)
    assert total == 2_063_688
    raw = K_BITS-3-H_BITS
    assert raw-width > 15_000_000
    print("Odd primes, wheel count, bit cap, progression bits, exceptions",
          total, count, width, raw-width, exceptions)
    assert 3*total/10**17+1/65535**2 < 3e-10
    old = l_value()
    ratio = (-log_tail).exp()/old
    print("L squared, log finite product, inverse tail center", old, log_tail, ratio)
    assert abs(ratio-1) < arb("0.0001")
    return ratio


def price(ratio):
    # The omitted D and A factors only increase the generic model after gcd rejection.
    dmass = Q(58_664_890, 10**9)+Q((166_096_418//25)-6_283_258, 2**28)
    amass = Q(3714, 100_000_000)
    assert dmass < Q(601, 10000) and dmass+2*amass < Q(61, 1000)
    # Integrate the class-one Brun-Titchmarsh bound on (B,B+s].
    def area(t):
        return (1+t).log()-t/(1+t)

    low, mid, top = (area(t) for t in (arb(1)/8, arb(1), arb(12)))
    bt = (arb(1)/B+low/16+(mid-low)/(72*arb(2).log())+
          (top-mid)/(84*arb(2).log())+arb(166_096_418//25)/(13*B))
    assert bt < arb('0.045')
    log_gain = (2*Q(45, 1000)+4*amass)*B/(B-4)
    assert log_gain < Q(91, 1000)
    error = arb("0.000000121")
    lower = ratio*(-error).exp()
    upper = ratio*(error+arb(log_gain.numerator)/log_gain.denominator).exp()
    print("Log exception cap, local gain low, high", float(log_gain), lower, upper)
    path = (2*N-2)*SQUARE_SECONDS+Q(2*N-M-1, 1000)
    reserve = 75*86400+Q(2**24, 1000)
    for gain in (float(lower), float(upper)):
        rate = 1.34042580e-7*gain
        trials = ceil(log(.5)/log1p(-rate))
        years = (reserve+(trials+1)*path)/(365*86400)
        print("Probability, nine guesses, tests, years",
              rate, 1-(1-rate)**9, trials, float(years))


if __name__ == "__main__":
    ctx.prec = 96
    begin = process_time()
    root_check()
    small()
    price(target_wheel())
    print("CPU", process_time()-begin)
