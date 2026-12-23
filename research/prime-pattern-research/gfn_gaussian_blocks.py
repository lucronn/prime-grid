"""Compatible dyadic tag blocks for fixed Gaussian factorizations."""

from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import accumulate, product
from math import isqrt
from random import Random
from struct import pack

from flint import arb, ctx, fmpz
from gmpy2 import is_prime

from gfn_gaussian_check import HIGH, LOW, M
from gfn_gaussian_pivots import JOBS
from gfn_gaussian_roots import (BANDWIDTH_YEAR, GRID, MIN_PRIMES, N, N0,
                                PROPOSALS, RANK, RATES, SCREEN, START, STOP,
                                lower_kl)

MAX_ORDER = 256
CLASS = Fraction(59, 100)
GAIN = Fraction(11729, 10000)
EPSILON = Fraction(1, 5000)
Q_CAP = Fraction(1, 25)


def check_blocks():
    """An independent leader solves each gate exactly once for fixed low images."""
    cases = overlaps = 0
    for g in (4, 8):
        words = list(product(range(4), range(2), (-1, 1)))
        samples = list(product(range(g), range(g//2)))
        blocks = {}
        for a, b, sign in words:
            # The second component has an even coefficient after the parity constraint.
            offset = int(sign < 0)
            blocks[a, b, sign] = [(offset+sign*(a*x+2*b*y)) % g for x, y in samples]
        for left, right in product(words, repeat=2):
            a, b, sign = left
            c, d, other = right
            if (sign*a-other*c) % 4 == (2*b-2*d) % 4 == 0:
                continue
            same = sum(x == y for x, y in zip(blocks[left], blocks[right], strict=True))
            assert same*2 <= len(samples)
            cases += 1
        # If the smaller leader x becomes the low factor of the other label,
        # x*1 and x*y can only pass simultaneously in the same left block.
        for target in range(g):
            hits = [(x, y) for x, y in product(range(g), repeat=2)
                    if x == target and (x+y) % g == target]
            assert hits == [(target, 0)]
            overlaps += 1
    merge = arb(".828")
    assert merge < 2/(1+arb(2).sqrt())
    for x, y in product(range(1, 40), repeat=2):
        t = arb(x)/(x+y)
        assert t.sqrt()+(1-t).sqrt() > 1+2*merge*t*(1-t)
    print("Different classes, overlap counterexamples, binary merges", cases, overlaps, 39**2)


def orbit_counts(limit):
    """The number of Gaussian unit orbits of norm n equals the chi_4 divisor sum."""
    counts = [0]*(limit+1)
    for d in range(1, limit+1, 2):
        for j in range(d, limit+1, d):
            if j % 9:
                counts[j] += 1 if d % 4 == 1 else -1
    return counts


def overload():
    bound = HIGH//457
    buckets = defaultdict(list)
    for n, reps in enumerate(orbit_counts(isqrt(bound))):
        if reps:
            kernel = 1
            for p, e in fmpz(n).factor():
                if p != 2 and e % 2:
                    kernel *= int(p)
            for size in (n*n, 2*n*n):
                if size <= bound:
                    buckets[kernel].extend([size]*reps)
    thresholds = {}
    for values in buckets.values():
        for top in set(values):
            count = sum(LOW*top <= HIGH*x and x <= top for x in values)
            for t in range(3, count+1):
                thresholds[t] = min(top, thresholds.get(t, bound+1))
    starts = [thresholds[t] for t in sorted(thresholds)]
    assert starts == [625, 2500, 32768, 62500, 83521]
    ceilings = [HIGH//start for start in starts]
    assert max(ceilings) < 457**2
    cofactors = list(accumulate(orbit_counts(max(ceilings)//457)))
    primes = [p for p in range(453, max(ceilings)+1, 4) if fmpz(p).is_prime()]
    assert primes[0] == 457
    high = [2*sum(cofactors[b//p] for p in primes if p <= b) for b in ceilings]
    assert high == [66672, 13558, 500, 180, 100]
    print("Thresholds, high axes and per-side overload", starts, high, sum(high))
    return sum(high)


def check_uniformity():
    # An ordered list of up to J labels together with a first axis per label.
    assert HIGH < 10000**2
    log_assignments = (JOBS+1)*arb(N*10**8).log()
    log_risk = arb(2).log()+log_assignments-2*arb(MIN_PRIMES)/5000**2
    assert log_risk < -290000000
    v = arb(MAX_ORDER+276)/N0
    cross = (1-arb(".59")**2-arb(".41")**2-arb(6*5101)/N0)/2
    minimum = 1/(1+v).sqrt()+arb(".828")*(cross-v-v.sqrt())
    assert minimum > arb(GAIN.numerator)/GAIN.denominator
    print("Uniform log risk, cross coefficient and gain", float(log_risk), float(cross),
          float(minimum))


def sample():
    rng = Random(20261221623)
    hist = Counter()
    digest = sha256()
    for _ in range(PROPOSALS):
        k = rng.randrange(START, STOP)
        q = 1+4*M*k
        if is_prime(q):
            assert fmpz(q).is_prime()
            hist[4*(k & -k)] += 1
            digest.update(pack("<Q", k))
    print("Prime occurrences, k SHA and order histogram", hist.total(), digest.hexdigest(),
          sorted(hist.items()))
    return hist


def endpoints(hist):
    x = arb(hist.total())/PROPOSALS
    p = arb(Q_CAP.numerator)/Q_CAP.denominator
    rate = x*(x/p).log()+(1-x)*((1-x)/(1-p)).log()
    assert x < p and rate*PROPOSALS > 14
    print("Upper prime-count log risk", float(-rate*PROPOSALS))
    control = spread = concentration = 0
    for g, count in hist.items():
        control += count*isqrt(4*GRID**2*N0//(g*(N0+g+276)))
        if g <= MAX_ORDER:
            spread += count*isqrt(4*GRID**2//g)
        concentration += count*(4*GRID//g)
    result = []
    for name, weighted in zip(("control", "spread", "concentrated"),
                              (control, spread, concentration), strict=True):
        low = Fraction(lower_kl(weighted), GRID)
        print("Score, sample mean and lower mean", name, weighted/(PROPOSALS*GRID), float(low))
        result.append(low)
    return result


def records(hist, excess):
    base, spread, concentrated = endpoints(hist)
    # Reuse the prior unsplit concentration event, tightening Q via the sample.
    root = Fraction(isqrt(N0*GRID**2), GRID)
    baseline = (STOP-START)*root*(base/2-Q_CAP/32000)
    gain = (STOP-START)*root*(GAIN*spread/2-2*EPSILON*Q_CAP)
    high = (STOP-START)*((CLASS*N0-2*excess)*concentrated/8-N0*EPSILON*Q_CAP)
    # The high-axis floor per n is positive, so n0 is the worst case.
    assert CLASS*concentrated/8 > EPSILON*Q_CAP
    print("Unsplit, spread before root factor, high-axis records",
          float(baseline), float(gain), float(high))
    return baseline, gain, high


def price(baseline, spread, high):
    traffic = []
    for b in range(23):
        targets = 1 << max(0, b-1)
        factor = 2*Fraction(isqrt(targets*GRID**2), GRID)
        count = min(factor*spread, high)
        charge = count*24/BANDWIDTH_YEAR
        gate = RANK*max(0, Fraction(16707, 1000)-b)*SCREEN
        traffic.append((gate, charge))
        if b == 12:
            control = factor*baseline*24/BANDWIDTH_YEAR
            earlier = Fraction("2282.660113")
            print("At b=12 control, spread, concentrated T4-years",
                  float(control), float(factor*spread*24/BANDWIDTH_YEAR), float(high*24/BANDWIDTH_YEAR))
            print("Ratios vs control and previous", float(charge/control), float(charge/earlier))
    best, cut = min((max(gate, charge), b) for b, (gate, charge) in enumerate(traffic))
    for rate in RATES:
        old, other, initial = map(Fraction, rate)
        total = initial+other+best
        print("Cut, screen, total, saving %, speedup, rejects budget", cut, float(best),
              float(total), float(100*(1-total/old)), float(old/total), total > old)


def main():
    with ctx.workprec(160):
        check_blocks()
        excess = overload()
        check_uniformity()
        price(*records(sample(), excess))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable block checks")
    main()
