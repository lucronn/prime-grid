"""Power images, packed dyadic translates and Fourier pricing of conic returns."""

from collections import Counter
from fractions import Fraction as Q
from math import comb, gcd, isqrt, prod

import numpy as np

from binomial_bounds import UPPER
from class_orbit import reduce_form, step
from cubic_short import TICKETS, X
from dyadic import N_BITS
from eta import SUPPLY
from probe import HI
from signed_root import factors


T = 1 << 24
EPSILON = Q(1, 10**20)


def interval_controls():
    counts = Counter()
    for m, n in ((9, 3), (15, 5), (21, 3), (27, 9)):
        for t in (1, 3, 5, 7, 9, 15):
            image = {(i*t % m, j*t % n) for i in range(m) for j in range(n)}
            delta = gcd(t, m)
            assert len(image)*delta >= m
            for u in (3, 5, 9, 15):
                other = {(i*u % m, j*u % n) for i in range(m) for j in range(n)}
                g = gcd(t, u)
                generated = {((i+x) % m, (j+y) % n)
                             for i, j in image for x, y in other}
                assert generated == {(i*g % m, j*g % n) for i in range(m) for j in range(n)}
                assert len(generated) <= len(image)*len(other)
                counts["gcd images"] += 1
            for radius in (1, 2):
                width = 2*radius+1
                centers = [(i, (i*i+i+1) % n) for i in range(m)]
                centers += [(i, 0) for i in range(0, m, 2)]
                target, disjoint = set(), set()
                for i, j in centers:
                    block = {((i+d) % m, j) for d in range(-radius, radius+1)}
                    hit = len(block & image)
                    assert hit*m <= (width+t)*len(image)
                    counts["partial hits"] += 0 < hit < width
                    target.update(block)
                    if not block & disjoint:
                        disjoint.update(block)
                base = np.zeros((m, n))
                for i, j in disjoint:
                    base[i, j] = 1
                majorant = sum(np.roll(base, z, axis=0)
                               for z in range(-4*radius, 4*radius+1))/width
                assert min(majorant[i, j] for i, j in target) >= 1
                mass = np.abs(np.fft.fft2(majorant)).sum()/base.size
                assert mass**2 <= 4*len(disjoint)/width+1e-10
                assert sum(majorant[i, j] for i, j in image) <= 4*len(disjoint)+1e-10
                one = np.zeros(m)
                one[:width] = 1
                spectrum = np.abs(np.fft.fft(one))
                for i in range(1, m):
                    assert spectrum[i] <= min(width, m/(2*min(i, m-i)))+1e-10
                counts["intervals"] += len(centers)
                counts["cover spectra"] += 1
    print("power images and Fourier checks", dict(counts))


def ideal_controls():
    counts = Counter()
    for e in (12, 16, 20, 24):
        for a in (3, 5, 7, 9, 11):
            q = a << e
            representatives = []
            for odd in range(1, 18, 2):
                for b in range(1, 2*odd, 2):
                    last, remainder = divmod(b*b+4*q-1, 4*odd)
                    if not remainder and gcd(odd, b, last) == 1:
                        representatives.append((odd, reduce_form(odd, b, last)))
            for norm, start in representatives:
                form = start
                for distance in range(1, 4*e+1):
                    form = step(form)
                    exponent = (distance+e//2)//e
                    residual = distance-exponent*e
                    for other, end in representatives:
                        if norm*other*a**exponent*(1 << abs(residual)) >= q:
                            continue
                        counts["norm checks"] += 1
                        if form == end:
                            assert residual == 0 and a**exponent <= norm*other
                            counts["forced returns"] += 1
    for s in range(1, 257, 2):
        for r in (1, 3, 15, 21, 35):
            options = prod(2 for _ in factors(r*s*s))
            assert options <= (1 << len(factors(r)))*sum(s % d == 0 for d in range(1, s+1))
            counts["residual menus"] += 1
    print("odd ideal checks", dict(counts))


def prime_measure():
    conductor = (N_BITS+28)*HI
    error = ((Q(4, 3)*(conductor/2+5)+2*192*HI)*(1 << 96)+conductor+2)/X
    assert error < 2*EPSILON/10
    # Omit primes below 2^65 before conditioning and account for the rounded weights.
    removed = Q(134*(1 << 65), X)+Q(268, TICKETS)
    split = (Q(1, 4)-error-2*removed)/2
    all_primes = Q(1, 4)+error+removed
    assert split > Q(1, 10) and split/all_primes > Q(1, 2)-EPSILON
    assert (error+2*removed)/(2*split) < EPSILON
    split_count = 3*2**180
    assert Q(X, 5)/(2*134) > split_count
    # Four-prime packing in the initial gcd test, then a sharper pair-spacing test.
    cutoff = (T-1)//81
    assert 8*192*cutoff < N_BITS-2
    assert comb(2**181, 4) < 2**(5*144) < comb(split_count, 4)
    assert comb(2**181, 3) > 2**(5*108)
    assert 6*192*2**18 < N_BITS-2
    assert comb(2**181, 2) > 2**360
    first = (N_BITS-2)//384+1
    gap = 2*((N_BITS-2)//768+1)
    exceptional = 1+(T-1-first)//gap
    assert exceptional == 19
    print("GRH absolute error/X, conditional bias, first exceptional, gap, cap",
          float(error), float((error+2*removed)/(2*split)), first, gap, exceptional)
    return exceptional


def prices():
    exceptional = prime_measure()
    n = N_BITS
    assert prod((5, 7, 11, 13, 17, 19, 23, 29)) > 2**28
    for bits in (0, 4, 6, 8, 32, 48, 56, 60, 64):
        height = 28+2*bits
        radius = n+2*bits+1
        width = 2*radius+1
        odd_menus = (1 << bits)*(3+bits*HI)/4 if bits else Q(1)
        menus = 129*odd_menus
        fourier = 2*(isqrt(menus.numerator//menus.denominator)+1)*EPSILON
        good = 4*menus*width/2**180
        numerator = 2*height+Q(28*(2*radius+T), n-2)
        denominator = n-3-2*height-Q(n+26, 2)-28-Q(2*radius*28, n-2)
        assert denominator > 0
        bad = 4*numerator/denominator
        risk = exceptional*bad+(T//2)*(good+fourier)
        whole = (Q(1, 2)+EPSILON+risk/2)**32
        assert SUPPLY*whole < Q(4421, 10**6)
        assert SUPPLY*UPPER*whole < Q(665, 10**12)
        print("s bits, exceptional, ordinary, bias, positive, all, entire mask",
              bits, *map(float, (exceptional*bad, T//2*good, T//2*fourier,
                                 risk, whole, SUPPLY*whole)))


if __name__ == "__main__":
    interval_controls()
    ideal_controls()
    prices()
