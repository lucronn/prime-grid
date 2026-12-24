"""Bracket binary-feedback discovery thresholds under the shared-coordinate model."""

from argparse import ArgumentParser
from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction as F
from itertools import product
from math import ceil, comb, isqrt
from pathlib import Path

from flint import arb, ctx

from gfn_family_four_dyadic_cap import check_constants, log_upper
from prime_thirteen_four_cross import (
    CUTOFF, FULL_GRID, MAX_MINOR, PROGRESSION, QUOTA, ceilings, incidence_sum, small_minor_excess,
)


INCIDENCE = 1_242_678_180_362
HEIGHT = 333_192_839
COEFFICIENT = "1.781072417990198"
TARGETS = ("0.5", "0.500089126765061")


def sieve_error():
    """Count four-term Bonferroni corrections in the two allowed classes mod 6."""
    primes = [p for p in range(5, 332) if all(p % a for a in range(2, isqrt(p)+1))]
    assert len(primes) == 65
    coefficients = [F(1), F(0), F(0), F(0), F(0)]
    for p in primes:
        for j in range(4, 0, -1):
            coefficients[j] -= coefficients[j-1]/p
    density = sum(coefficients)/3
    error = 2*sum(comb(len(primes), j) for j in range(5))
    assert density < F(1, 10) and error < 1 << 21
    for hits in range(66):
        partial = sum((-1)**j*comb(hits, j) for j in range(5))
        assert partial >= int(hits == 0)
    print("Sieve primes, density upper estimate, boundary error", len(primes), float(density), error)


def exceptional(cut):
    """Price each order separately using the better of three rigorous bounds."""
    total = F(0)
    for k in range(3, 97):
        stride = max(PROGRESSION, 1 << k)
        start = ceil(F(cut, stride))
        count = (1 << k)//105
        direct = F(count, start)
        two_classes = F(2, start)+log_upper(1+3*direct)/3
        sieve = F((1 << 21)+1, start)+log_upper(1+10*direct)/10
        total += F(PROGRESSION, stride)*min(direct, two_classes, sieve)
    tail = F(2*PROGRESSION, 1 << 97)*(1+98*F(7, 10))
    assert total+tail < F(484, 10**9)
    return total+tail


def small_check():
    """Maximize one-step gain by choosing any subset separately at each transcript."""
    vectors = ((1, 0), (0, 1), (1, 1), (1, 2))
    masks = range(1, 1 << len(vectors))
    tests = 0
    for n in (4, 5, 6):
        law = Counter()
        for x, y in product(range(n), repeat=2):
            values = [(a*x+b*y) % n for a, b in vectors]
            seen = tuple(v == 1 for v in values)
            strikes = sum(1 << i for i, v in enumerate(values) if v == 0)
            law[seen, strikes] += 1
        gains = {}
        distances = [F(0) for _ in vectors]
        transcripts = {obs for obs, _ in law}
        for seen in transcripts:
            mass = sum(count for (obs, _), count in law.items() if obs == seen)
            for i in range(len(vectors)):
                hit = sum(count for (obs, hits), count in law.items() if obs == seen and hits >> i & 1)
                distances[i] += abs(F(hit, n)-F(mass, n*n))/2
            for mask in masks:
                killed = sum(count for (obs, hits), count in law.items()
                             if obs == seen and hits & mask == mask)
                gains[seen, mask] = (F(mass, n**mask.bit_count())-killed)/(n*n)
        for possible in masks:
            single, multiple, best = F(0), F(0), F(0)
            options = [m for m in masks if m & possible == m]
            for seen in transcripts:
                single += sum(max(0, gains[seen, m]) for m in options if m.bit_count() == 1)
                multiple += max([0]+[gains[seen, m] for m in options if m.bit_count() > 1])
                best += max([0]+[gains[seen, m] for m in options])
            assert multiple <= F(1, n*n) and best <= single+multiple
            # Direct conditional TV for each row is the singleton charge.
            assert single == sum(dist/n for i, dist in enumerate(distances) if possible >> i & 1)
            tests += 1
    print("Optimized one-column policy checks", tests)


def rational(x, kind):
    return kind(x.numerator)/x.denominator


def crossing(rate, adjustment, target):
    """Use logarithms to locate the crossing, then enclose both adjacent probabilities."""
    level = target-adjustment
    real = (1-level).log()/(1-rate).log()
    count = int(real.ceil().unique_fmpz())
    previous = 1-(1-rate)**(count-1)+adjustment
    reached = 1-(1-rate)**count+adjustment
    assert previous < target <= reached
    return count, previous, reached


def unequal_priors(d, total, mass, base):
    """Compare K−1 adaptive tests with the fixed K highest-rate rows."""
    high, low = F(9, 10**7), F(1, 10**9)
    r = 1_565_000-1
    # Two positive terms of 2 atanh(2/3) bound log(5) from below.
    assert r*high/(1-high) < 2*(F(2, 3)+F(2, 3)**3/3)
    distance = 224*total
    assert base < F(1, 10**18) and distance < F(24, 10**6)
    for e, ratio, cap in ((F(0), high/low, F(107, 1000)),
                          (mass/d, F(13*d, 10), F(985, 1000))):
        inflated = ratio*r*e/((1-e)*(1-high))
        replacement = ratio*distance/(1-e)+(1+MAX_MINOR)*base/low
        normalized = inflated+5*replacement
        assert normalized < cap < 1
        print("Unequal priors, d, exceptional, ratio cap, normalized bound",
              d, bool(e), float(ratio), float(normalized))


def compare(cut, d, sites, reveal, total, mass, quota, base):
    rate = arb(COEFFICIENT)*arb(cut).log()/arb(2).log()/HEIGHT
    free = mass/d if reveal else F(0)
    high = rate/(1-rational(free, arb))
    extra = high*rational(total*sites, arb)+rational(base, arb)
    debit = rational(MAX_MINOR*base, arb)
    # Independent decimal reconstruction in whole screening windows.
    windows = cut >> 46
    assert windows << 46 == cut
    p = Decimal(COEFFICIENT)*(46+Decimal(windows).ln()/Decimal(2).ln())/HEIGHT
    optimistic = p/(1-rational(free, Decimal))
    bonus = optimistic*rational(total*sites, Decimal)+rational(base, Decimal)
    loss = rational(MAX_MINOR*base, Decimal)
    results = []
    for label in (*TARGETS, "same list"):
        if label == "same list":
            goal = 1-(1-rate)**quota-debit
            goal_dec = 1-(1-p)**quota-loss
            exact = quota
        else:
            goal = arb(label)
            goal_dec = Decimal(label)
            exact, _, _ = crossing(rate, -debit, goal)
            assert exact == ceil((1-goal_dec-loss).ln()/(1-p).ln())
        needed, previous, reached = crossing(high, extra, goal)
        assert needed == ceil((1-goal_dec+bonus).ln()/(1-optimistic).ln())
        assert needed <= exact
        assert 1-(1-rate)**(exact-1)+debit < goal
        if sites == 224 and (not reveal or label == "same list"):
            assert exact == needed
        if sites == 224 and reveal:
            assert exact-needed <= 1
        results.append((exact, needed))
        if sites == 224 and label == "0.5":
            print("Adjacent optimism", cut, d, reveal, previous.str(18), reached.str(18))
    print("Depth, d, offsets, E, sufficient/necessary at .5, .500089..., same list",
          float(arb(cut).log()/arb(2).log()), d, sites, reveal, *results)


def main(live):
    check_constants()
    sieve_error()
    small_check()
    if live:
        assert incidence_sum(live) == INCIDENCE
    excess = small_minor_excess()
    for cut, quota in ((CUTOFF, QUOTA), (1 << 85, 1_537_119)):
        mass = exceptional(cut)
        print("Depth cutoff and exceptional ppm", cut, float(mass*10**6))
        for d in (1, 2):
            _, total = ceilings(cut, d, INCIDENCE, excess)
            base = F(1, d*d*(cut//PROGRESSION-1))
            unequal_priors(d, total, mass, base)
            for sites in (224, FULL_GRID):
                for reveal in (False, True):
                    compare(cut, d, sites, reveal, total, mass, quota, base)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable finite and interval checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("live", nargs="?", type=Path, help="Recompute the published 40-bit incidence sum")
    with ctx.workprec(224), localcontext() as context:
        context.prec = 60
        main(cli.parse_args().live)
