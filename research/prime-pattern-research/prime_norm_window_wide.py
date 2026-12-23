"""Negative residues for two guarded windows in the three-row search."""

from collections import Counter
from fractions import Fraction
from itertools import islice
from math import isqrt, prod
from random import Random

import numpy as np
from flint import acb, arb, ctx

from prime_norm_window_heat import Row, count_signed, select, word
from prime_norm_window_radial import transform
from prime_norm_window_turns import H, WIDTHS, constant, positive, proof, trial
from structure import primes_through


PRIME = 1451
WIDTH = 2*PRIME**2
ANCHOR_BITS = 166_100_000


def exceptions(a, scale_prime, multiplier):
    """Indices whose odd inert valuations can all be at omitted primes."""
    center = multiplier*a
    limit = center+WIDTH-1
    bases = [3**7, a]
    if scale_prime > 1:
        bases.append(scale_prime)
    assert prod(bases) > limit
    counts = count_signed(limit//min(bases))
    result = set()
    for base in bases:
        for k in range(1, limit//base+1):
            d = center-base*k
            if counts[k] and 0 < abs(d) < WIDTH:
                result.add(d)
    return result


def guard(primes, a, scale_prime, multiplier):
    """Verify all offsets independently of the shorter exception list."""
    scale = multiplier*scale_prime**2
    center = multiplier*a
    limit = center+WIDTH-1
    assert center > WIDTH and a in primes and a % 8 == 3
    assert scale_prime == 1 or scale_prime in primes and scale_prime % 4 == 3
    assert (a+2*scale_prime**2) % 7 == 0
    assert (a+scale_prime**2) % 3**6 == 0
    assert (a+scale_prime**2) % 3**7 != 0
    bits = limit.bit_length()+1
    modulus = 2**bits
    residue = -a*pow(scale_prime**2, -1, modulus) % modulus
    assert residue % 8 == 5
    assert (scale*residue+center) % (modulus*multiplier) == 0
    extra = bits-3
    patches = exceptions(a, scale_prime, multiplier)
    # The index is n=center-d. A passing odd part of n must be 3 mod 4.
    possible = np.zeros(limit+1, dtype=bool)
    for shift in range(limit.bit_length()):
        possible[3 << shift::4 << shift] = True
    possible[:center-WIDTH+1] = False
    possible[center] = False
    factors = []
    for p in primes:
        if p > limit:
            break
        if p % 4 != 3 or p in (3, scale_prime, a):
            continue
        power = p
        while power <= limit:
            if power*p <= limit:
                # Remove exactly the odd valuation without touching higher ones.
                block = possible[power::power]
                kill = np.ones(len(block), dtype=bool)
                kill[p-1::p] = False
                block[kill] = False
            else:
                possible[power::power] = False
            power *= p*p
        # power/p equals p to the least even exponent above the last odd valuation.
        lift = power//p
        label = -center*pow(scale, -1, lift) % lift
        assert label % p and (scale*label+center) % lift == 0
        if p == 7:
            assert label % 7 == 2
        factors.append(lift//p)
    # At three, all valuations of n below six transfer unchanged.
    for level in (1, 3, 5):
        block = possible[3**level::3**level]
        block[::3] = False
        block[1::3] = False
    remaining = set(center-int(n) for n in np.flatnonzero(possible))
    assert remaining <= patches
    spares = iter(p for p in primes if p > limit and p % 4 == 3)
    ordinary = len(factors)
    for d in sorted(patches):
        p = next(spares)
        assert abs(d) < p <= 2**25
        label = (p-d)*pow(scale, -1, p*p) % (p*p)
        assert label % p and (scale*label+d) % (p*p) == p
        factors.append(p)
    # Directed upper bound without forming the full period.
    chunks = iter(factors)
    while chunk := list(islice(chunks, 128)):
        extra += prod(chunk).bit_length()
    assert extra < 6_350_000
    print("physical", scale, "half width", WIDTH//scale, "ordinary", ordinary,
          "patches", len(patches), "uncovered before patches", len(remaining),
          "offsets", 2*WIDTH-2, "period extra bits <=", extra)


def budget():
    assert H//2+31+66-ANCHOR_BITS < -180
    assert H//2+30+128-ANCHOR_BITS < -130
    assert H//2-ANCHOR_BITS < -130
    with ctx.workprec(128):
        two = arb(2)
        eps = two**-180
        lo = 1/(arb("0.03247138845")*H*two.log())-eps
        hi = 1/(arb("0.03225094861")*(H-34)*two.log())+eps
        pair = hi**2+eps
        risk = 1/(arb("0.03225094861")*(H-290)*two.log()*2**25)+two**-126
        gross = arb(0)
        for n in reversed(WIDTHS):
            assert gross < arb(".75")
            gross += (1-gross)*(n*lo-n*(n-1)*pair)
        net = gross-risk*sum(WIDTHS)-arb(".002002")-two**-60
        assert lo > two**-27 and net > arb(".5137469")
        print("floor", net, "draw bytes", 3*((ANCHOR_BITS+7)//8+(ANCHOR_BITS-66+7)//8))
    seconds = (365-75)*86400-3*3600-120
    seconds -= Fraction(sum(WIDTHS), 1000)
    seconds -= (652_514_127+664_385_680)*Fraction(".0066899224")
    assert int(seconds) == 16_226_733
    print("seconds", int(seconds), "fixed cutoff ratio", float(Fraction(WIDTH, 6032)**2))


def profile(s):
    return (1-s*s)**3*(1+s-9*s*s)


def mesh(hist, label, scale, width):
    radius = scale*width
    return sum(hist[scale*label+d]*profile(Fraction(d, radius)) for d in range(1-radius, radius))


def translations():
    """Direct translated and merged profiles, including nonguarded controls."""
    stats = Counter()
    hist = count_signed(100_000)
    for p in (3, 7, 11):
        for width in (1, 2):
            for label in range(13, 400, 24):
                small = mesh(hist, label, p*p, width)
                large = mesh(hist, label, 2*p*p, width)
                scale = 2*p*p
                radius = scale*width
                combined = 2*small-large
                independent = sum((-1)**abs(d)*hist[scale*label+d]*profile(Fraction(d, radius))
                                  for d in range(1-radius, radius))
                assert combined == independent
                assert hist[label] == hist[label*p*p] == hist[label*scale]
                stats["panels"] += 1
                stats["guard missing"] += combined != hist[label]
                stats["sign missing"] += combined != large
    for label in range(13, 400, 24):
        stats["split prime error"] += hist[25*label] != hist[label]
    assert stats["guard missing"] and stats["split prime error"] and stats["sign missing"]
    print("translation", dict(stats))


def gaussian():
    """Infinite Fourier check by Gaussian sums on a centered lattice."""
    hist = np.array(count_signed(100_000))
    k = np.arange(len(hist))
    stats = Counter()
    for p in (3, 7, 11):
        scale = 2*p*p
        lower = k % scale == p*p
        for ratio in (.5, 1., 2., 3.):
            t = p*p*ratio
            spatial = hist*np.exp(-np.pi*t*k/scale)
            target = np.sum(spatial[::2])-np.sum(spatial[1::2])
            dual = scale/t*hist*np.exp(-np.pi*k/t)
            assert abs(np.sum(dual[lower])-target) < 1e-11
            stats["panels"] += 1
            stats["wrong class"] += int(abs(np.sum(dual[k % scale == 0])-target) > 1e-7)
            stats["visible"] += int(target > 1e-9)
    assert stats["visible"] == stats["panels"]
    print("Gaussian", dict(stats))


def observed_gaps():
    """Full translated counts at width 1/2 with a signed smooth profile."""
    hist = count_signed(1_200_000)
    stats = Counter()
    for m in range(13, 65_000, 24):
        if any(hist[18*m-8:18*m]) or any(hist[18*m+1:18*m+9]):
            continue
        fine = sum(hist[18*m+d]*profile(Fraction(d, 9)) for d in range(-8, 9))
        coarse = sum(hist[9*m+d]*profile(Fraction(2*d, 9)) for d in range(-4, 5))
        assert 2*coarse-fine == hist[m] == 8*positive(m, 4)
        stats["panels"] += 1
        stats["odd"] += (hist[m]//8) % 2
        stats["wider failed"] += mesh(hist, m, 18, 1) != hist[m]
    assert stats["odd"] and stats["wider failed"]
    print("observed", dict(stats))


def cutoff():
    """Derivative transfer to the Bessel kernel and physical tail budget."""
    stats = Counter()
    with ctx.workprec(112):
        for m in (13, 37):
            for w in (1, 4):
                for k in (1, 2, 7, 25):
                    freq = arb.pi()*arb(k).sqrt()

                    def shifted(s, analytic):
                        radius = (m+w*s).sqrt(analytic=analytic)
                        legendre = (5*s**3-3*s)/2
                        return legendre*(radius/freq)**3*(2*freq*radius).bessel_j(3)

                    value = 48*arb.pi()*acb.integral(shifted, -1, 1).real/w**2
                    assert value.overlaps(transform(m, k, w, False))
                    assert value.rad() < arb(2)**-48
                    stats["derivative transfers"] += 1
    degree = 2**28
    # R=2^30 D/w. Allow all integer frequencies, all slots, and full packed weights.
    tail_exponent = H+60+10+23+6030+23+23-2*degree
    assert tail_exponent < -200_000_000
    assert WIDTH < 2**23 and 2*6032 < WIDTH
    print("cutoff", dict(stats), "tail exponent", tail_exponent)


def miniature_rows():
    """Check selection at isolated centers independently of the gap construction."""
    stats = Counter()
    depth = 4
    step = 56*3**depth
    first = constant(3**depth, 7)
    rng = Random(9847)
    p = 3
    for _ in range(96):
        rows = [Row(first+step*rng.randrange(62), step*rng.randrange(1, 4), d) for d in (3, 2, 1)]
        packed = 0
        check = 0
        counts = [0, 0, 0]
        for label, weight in word(rows, 6):
            left = 2*positive(label*p*p, 4)
            right = sum(isqrt(2*label*p*p-x*x)**2 == 2*label*p*p-x*x
                        for x in range(1, isqrt(2*label*p*p)+1, 2))
            assert right % 2 == 0
            oriented = left-right//2
            assert oriented == positive(label, 4)
            packed += weight*oriented
            check += weight*(oriented % 2)
            stats["sites"] += 1
        for i, row in enumerate(rows):
            counts[i] = sum(positive(row.start+j*row.step, 4) for j in range(row.width))
            assert counts[i] < 64
        assert packed == sum(w*positive(n, 4) for n, w in word(rows, 6))
        chosen, label = select(rows, packed, 6)
        assert (chosen, label) == select(rows, check, 6)
        stats["row "+str(chosen+1)] += 1
        if label is not None:
            ok = proof(label, depth)
            assert ok == trial(label)
            stats["proved" if ok else "reject"] += 1
        else:
            stats["empty"] += 1
    print("selection", dict(stats))


if __name__ == "__main__":
    supply = primes_through(9_000_000)
    guard(supply, 2_178_203, PRIME, 2)
    guard(supply, 4_341_923, 1, 1)
    budget()
    translations()
    gaussian()
    observed_gaps()
    cutoff()
    miniature_rows()
