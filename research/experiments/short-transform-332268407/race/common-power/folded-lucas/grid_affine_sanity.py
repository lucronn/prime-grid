"""Bound adaptive uniform draws on one affine line, with an independent BT check."""
from fractions import Fraction
from functools import cache
from itertools import product
from math import comb, factorial, gcd, isqrt, prod

from flint import arb, ctx

from grid_affine_depth import (BITS, D_BITS, FACTORS, LEAVES, M, N, RETRY_CUTOFF,
                               T4_YEAR_BYTES, TEST_BYTES, TWO, W, mertens, primary)
from grid_strip_holdout import small_primes


def check_periods():
    """Exactly average the normalized survivor error over complete small periods."""
    primes = (3, 5, 7, 11)
    period = prod(primes)
    width = 24
    mean = Fraction(width*prod(p-1 for p in primes), period)
    strides = (1, 3, 15, 35, 77, period)
    for b in strides:
        common = gcd(b, period)
        multiplier = prod(Fraction(p, p-1) for p in primes if b % p == 0)
        total = 0
        squared = 0
        for a in range(period):
            first = 1+26*a
            viable = gcd(first, common) == 1
            count = sum(gcd(first+26*i*b, period) == 1 for i in range(width))
            assert viable or count == 0
            total += count
            squared += (count-mean*multiplier*viable)**2
        assert total == period*mean
        assert squared <= period*mean
    print("Exact small-period checks including common exclusions", len(strides)*period)


def check_adaptation():
    """Solve tiny nested screens by exact recursion, including switches after misses."""
    caps = (5, 4, 3)

    @cache
    def optimum(primes, counts, used, deepest):
        best = Fraction(0)
        for depth, cap in enumerate(caps):
            if used >= caps[max(depth, deepest)]:
                continue
            size = primes+sum(counts[depth:])
            if not size:
                continue
            hits = Fraction(primes)
            for group in range(depth, len(caps)):
                if counts[group]:
                    remaining = list(counts)
                    remaining[group] -= 1
                    hits += counts[group]*optimum(primes, tuple(remaining), used+1,
                                                  max(depth, deepest))
            best = max(best, hits/size)
        return best

    cases = 0
    for primes in range(1, 5):
        for counts in product(range(7), repeat=len(caps)):
            fixed = []
            for depth, cap in enumerate(caps):
                size = primes+sum(counts[depth:])
                draws = min(size, cap)
                fixed.append(1-Fraction(comb(size-primes, draws), comb(size, draws)))
            assert optimum(primes, counts, 0, 0) == max(fixed)
            cases += 1
    print("Exact adaptive comparisons to the best fixed depth per line", cases)


def constants():
    """Uniform bounds for every bin and every eligible fixed q."""
    density = arb(W)/prod(p-1 for p in FACTORS)
    k_bits = N-BITS*LEAVES-W.bit_length()
    assert k_bits > D_BITS+54 and RETRY_CUTOFF == 4096
    assert 2*LEAVES/(TWO**511-1) < TWO**-492
    assert TEST_BYTES == 9_186_953_301_800_082
    high = mertens(86)[1]
    assert 2*high.log() < 10 and density/high > arb(1)/20
    # Bonferroni at orders 255 and 256 for one or two positions.
    truncation = arb(10)**256/factorial(256)
    rounding = 257*TWO**(87*256-k_bits)
    assert truncation + rounding < TWO**-827
    assert (20**2+2*20+1)*TWO**-827 + TWO**-54 < TWO**-53
    common = [p for p in small_primes(RETRY_CUTOFF) if p > 19]
    assert prod(common).bit_length() < 6000
    acceptance = prod(1-arb(1)/p**2 for p in common)-TWO**-100
    assert acceptance > arb("0.98") and TWO**-54/acceptance < TWO**-53
    bt = 2*M*density*(1+TWO**-492)/((D_BITS+54)*TWO.log())
    return density, acceptance, bt


def adaptive(years, density, acceptance, prime_upper):
    """Pay for the deepest visited bin on each path of previous misses."""
    available = T4_YEAR_BYTES*years
    reference = available//(2*TEST_BYTES)
    assert reference > 1
    rates = []
    variance = arb(0)
    previous = None
    for quarter in range(4*60, 4*86+1):
        cutoff = isqrt(isqrt(1 << quarter))
        charge = arb(0)
        if previous is not None:
            log_y = arb(previous).log()
            primes = (1-arb("0.05")/log_y**2)*previous/log_y
            charge = (primes-len(FACTORS))/8
        if charge > available:
            break
        draws = int(((available-charge)/TEST_BYTES).floor().unique_fmpz())
        assert draws >= 1
        mean = M*density/mertens(arb(cutoff).log()/TWO.log())[1]
        pool = mean-draws+1
        assert pool > 0
        variance += (mean/pool)**2*(1/mean+TWO**-53)
        rates.append((max(draws, reference)/pool, quarter, draws))
        previous = cutoff
    assert rates and charge > available
    rate, peak, draws = max(rates)
    assert all(rate > value for value, quarter, _ in rates if quarter != peak)
    variance /= acceptance
    portion = rate*prime_upper*(1+TWO**-53)/reference
    assert 0 < portion < 1
    main = 1-(1-portion)**reference
    bound = main+(main*variance).sqrt()+variance
    print("Years, bins, reference count, peak bits, draws, squared error, upper",
          years, len(rates), reference, peak/4, draws, variance.str(12), bound.str(15))
    return bound


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.prec = 192
    ctx.threads = 1
    check_periods()
    check_adaptation()
    density, acceptance, bt = constants()
    print("Fixed q and fresh A,B, Brun-Titchmarsh first moment", bt.str(12))
    assert adaptive(1, density, acceptance, bt) < arb("0.001151")
    assert adaptive(529, density, acceptance, bt) < arb("0.49964")
    _, _, _, high, _, _, loss = primary()
    print("Fresh q and fresh A,B, first moment", high.str(12))
    assert adaptive(1, density, acceptance, high)+loss < arb("0.0003842")
    assert adaptive(1556, density, acceptance, high)+loss < arb("0.499775")
