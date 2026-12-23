"""Prime density and exact subprogressions for the floor of a sixteenth-fifteenths power."""
from hashlib import sha256
from math import factorial, gcd, log, prod
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_flat_transfer import mertens
from grid_strip_holdout import small_primes

N = 332_192_810
B = 166_096_404
S = 166_096_406
STRIPS = ((3, 20_762_049, 0), (37, 10_381_020, S))


def bounds():
    two = arb(2)
    ln2 = two.log()
    assert 100_000_000*arb(10).log() < N*ln2 < (N+1)*ln2 < 100_000_001*arb(10).log()
    assert N == B+S and B+1 < S and not S % 2
    assert (N+1)*ln2 < 2**28 and 2*N < 2**30
    gamma = arb(15)/16
    # Normalized coefficients of derivatives of x^gamma and x^(gamma+i).
    assert gamma*(1-gamma) > arb("0.05") and gamma**2*(1-gamma) > arb("0.05")
    assert 8*two**-12 < arb("0.002")
    assert arb("1.2")/((N-1)*ln2)**2 + two**-1000 < two**-54
    # All exponents below are scaled by 10,000, to avoid floating point.
    assert 725+gamma*10000 < 10125
    assert 2*4000+10125 < 2*9070
    assert 10125+1600-15000 < -3200
    assert 5000-1600-9375 < -3200
    assert (10000-1600//2) == 9200
    assert (9375-9200)*N > 5_000_000*10000
    assert 725-64*50 < -675
    assert B*50 > 830_000*10000
    assert (2*9375-10125)*B > (2*70_000_000+3_000_000)*10000
    low = mertens(84*ln2, -1)
    high = mertens(84*ln2, 1)
    assert (high/2).log() < 4
    assert arb(4)**128/factorial(128)+two**-1000 < two**-460
    assert high < 128 and two**-460*high < two**-450
    lower = low*(1-two**-54)/((N+1)*ln2*(1+two**-450))
    upper = high*(1+two**-54)/(N*ln2*(1-two**-450))
    print("Direct floor screened rate, relative to modeled Mersenne leader", lower, upper,
          2_231_746*lower, 2_231_746*upper)
    for rate, expected in ((lower, 1_539_148), (upper, 1_538_967)):
        assert 1-(1-rate)**(expected-1) < arb("0.5") < 1-(1-rate)**expected
        print("Independent tests, percent in 14", expected, 100*(1-(1-rate)**14))
    for b, least in ((35_000_000, 162_146), (72_600_000, 336_338),
                     (36_300_000, 168_169)):
        rate = (high/(b*ln2)+two**-1000)/(1-two**-450)
        assert 1-(1-rate)**(least-1) < arb("0.5") < 1-(1-rate)**least
        print("Selberg b, per-test ceiling, minimum tests", b, rate, least)
    for a, d, shift in STRIPS:
        height = arb(a).log()/ln2+d
        scale = N-shift
        assert scale-1 < 16*height < scale-arb("0.5")
        assert 7*height > (145_334_354 if not shift else 72_667_176)
        assert 7*height-7 > (145_200_000 if not shift else 72_600_000)+1000
    assert label(37, 10_381_020, S, 2, 37) == 0
    assert label(37, 10_381_020, S, 17, 37) == 0


def label(a, d, shift, u, modulus):
    """Evaluate the target label by the exact local linearization, reducing first."""
    t = a*pow(2, d, 15*modulus)
    m = pow(t, 16, modulus) + 16*t*u//15
    if shift:
        return (1+pow(2, shift, modulus)*(2*m+1)) % modulus
    return (2*m+1) % modulus


def full_strips():
    primes = tuple(small_primes(16_381))
    wheel = prod(primes)
    for a, d, shift in STRIPS:
        step = 15 if shift else 5
        stride = 3*step if shift else step
        start = []
        for r in range(step):
            if shift:
                hits = [r+step*j for j in range(3) if label(a, d, shift, r+step*j, 24) == 17]
                assert len(hits) == 1
                r = hits[0]
            start.append(r)
        count = (1 if shift else 3)*2**20
        digest = sha256()
        kept = 0
        for r in start:
            flags = bytearray([1])*count
            for p in primes:
                first = label(a, d, shift, r, p)
                # a*stride is divisible by 15 for both families.
                delta = 32*(a*stride//15)*pow(2, d+shift, p) % p
                assert (first+delta) % p == label(a, d, shift, r+stride, p)
                if not delta:
                    if not first:
                        print("Entire strip excluded, residue, stride, divisor", r, stride, p)
                        assert (r, stride, p) == (32, 45, 37)
                        flags = bytearray(count)
                        break
                    continue
                offset = -first*pow(delta, -1, p) % p
                flags[offset::p] = bytes(len(range(offset, count, p)))
            for pos in (0, count//3, count//2, count-1):
                u = r+stride*pos
                assert flags[pos] == (gcd(label(a, d, shift, u, wheel), wheel) == 1)
                if shift:
                    assert label(a, d, shift, u, 24) == 17
            digest.update(flags)
            kept += flags.count(1)
        print("Full shift, strip residues, labels, survivors, SHA-256", shift, start,
              count*len(start), kept, digest.hexdigest())
        assert kept == (2_617_085 if shift else 1_818_373)


def m_from_j(j, c):
    return int(fmpz((3*j-c)**16//3**16).root(15))


def j_from_m(m, c):
    value = fmpz(3**16*m**15)
    floor = int(value.root(16))
    return (floor+(floor**16 != value)+c+2)//3


def reduced():
    bits = 18
    first = 2**(bits-1)
    stop = 2**bits
    wheel = prod(small_primes(53))
    for c in range(3):
        labels = [m_from_j(j, c) for j in range(j_from_m(first, c), j_from_m(stop, c))]
        inverse = [j_from_m(m, c) for m in range(first, stop+1)]
        assert labels == [first+i for i, gap in enumerate(np.diff(inverse)) if gap]
        assert len(set(labels)) == len(labels)
        for shift in (0, bits+2):
            hits = screened = 0
            for m in labels:
                n = 2*m+1
                if shift:
                    n = 1+(n << shift)
                prime = bool(fmpz(n).is_prime())
                if gcd(n, wheel) == 1:
                    screened += 1
                else:
                    assert not prime
                hits += prime
                if shift and n % 24 == 17:
                    assert prime == (pow(3, n//2, n) == n-1)
            print("Phase thirds, shift, positions, screened, prime", c, shift, len(labels),
                  screened, hits)
    tested = 0
    for t in (2, 3, 4, 5, 7, 13, 37):
        for u in set(range(min(t**7, 1000))) | {t**7-1, t**7-2, t**7//2}:
            assert m_from_j(t**15+u, 0) == t**16+16*t*u//15
            tested += 1
    print("Exact local linearizations", tested)


def vaughan():
    """Verify the four convolution terms on every n through a small test window."""
    stop = 8192
    limit = int((stop//2)**0.2)
    mu = np.ones(stop, dtype=np.int64)
    lam = np.zeros(stop)
    for p in small_primes(stop):
        mu[p::p] *= -1
        mu[p*p::p*p] = 0
        power = p
        while power < stop:
            lam[power] = log(p)
            power *= p
    mu[0] = 0
    logs = np.log(np.maximum(np.arange(stop), 1))

    def convolution(a, b):
        out = np.zeros(stop)
        for d in np.flatnonzero(a):
            out[d::d] += a[d]*b[1:(stop-1)//d+1]
        return out

    short = np.arange(stop) <= limit
    small = lam*short
    one = np.ones(stop)
    type_i = convolution(mu*short, logs) - convolution(convolution(mu*short, small), one)
    type_ii = convolution(mu*~short, convolution(lam*~short, one))
    assert np.max(abs(type_i+small+type_ii-lam)) < 1e-11
    n = np.arange(stop//2, stop)
    for sign in (-1, 1):
        m = (n+sign)/2
        g = m**(15/16)*(1+np.sin(np.log(m)+0.7)/4096)+0.125*m
        for h in (1, 3, 7):
            phase = np.exp(2j*np.pi*((h*g) % 1))
            assert abs(np.sum((type_i[n]+type_ii[n]-lam[n])*phase)) < 1e-9
    print("Vaughan identity, complete coefficient count", stop-1)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 180
    start = process_time()
    bounds()
    full_strips()
    reduced()
    vaughan()
    print("CPU seconds", process_time()-start)
