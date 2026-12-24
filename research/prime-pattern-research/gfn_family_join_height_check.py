"""Independent Decimal and finite checks for GFN price and height prefixes."""

from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
from itertools import accumulate, product
from math import isqrt, log1p

import numpy as np

import gfn_family_four_even_margin_check as check


HEIGHT = 333_192_839
SIZE = 4_093_353
FINAL = 85*16
DEBIT = 956
RANK_DIGESTS = (
    "60cf9f5b75b351ed5d20fc514036f5773511c5af5d304b2865e2a7ce3913dad3",
    "c7621734eaec5d91800a5d62b3ad62c0bec225227ea2662c124b452ef16e3027",
)


def sign_error(x, degree):
    """Upper bound on the field-product log error using only rational arithmetic."""
    assert degree in (1 << 21, 1 << 23)
    # The bit length of x^1024 brackets log2(x) within 1/1024.
    bits = (x**1024).bit_length()-1
    log_lo = F(693147180559, 10**12)
    log_hi = log_lo+F(1, 10**12)
    pi_lo = F(3141592653589, 10**12)
    lower = bits*log_lo/1024
    upper = (bits+1)*log_hi/1024
    d = 2*degree
    discriminant = log_hi*(d*degree.bit_length()+(159 << 21))
    intercept = (1/(2*pi_lo)+2/lower)*discriminant+d
    slope = d*(1/(8*pi_lo)+2/lower**2)
    start = intercept+slope*upper+2*(1+1/lower)*(intercept+slope*(upper+2))
    end = (intercept+256*slope*log_hi)/(1 << 128)
    return start/isqrt(x)+end+F(d, x)+F(d*d, 2*(x-1-d))


@cache
def upper(h):
    """Use floating point only to locate the two integers checked in Decimal."""
    if h == 0:
        return 36
    assert 0 < h <= 17_584+17_518
    lo, hi = h, 2**20
    while hi-lo > 1:
        mid = (lo+hi)//2
        if mid-h-h*log1p((mid-h)/h) < 36:
            lo = mid
        else:
            hi = mid
    with localcontext(prec=72):
        below = lo-h-h*(D(lo)/h).ln()
        above = hi-h-h*(D(hi)/h).ln()
        assert below < 36-D("1e-50") and above > 36+D("1e-50")
    return hi


def short_floor(size, h, *, proposals=2**20):
    if not size:
        assert h == 0
        return 0
    exposure = D(45*65_536*SIZE*upper(h)) / (proposals*65_535*size)
    estimate = size*(-exposure).exp()
    assert estimate < D(".5") or abs(estimate-round(estimate)) > D("1e-45")
    return int(estimate)


def tables(paths):
    for path, expected in zip(paths[1:], RANK_DIGESTS, strict=True):
        assert sha256(path.read_bytes()).hexdigest() == expected
    counts, hits = check.audit.census(paths[0], paths[1:])
    assert counts.total() == SIZE and [x.total() for x in hits] == [17_584, 17_518]
    ranked = check.ranked_classes(counts, D(492_295_285_250)/489_359_784_594)
    original = check.ranked_classes(counts, D(498_989_671_330)/489_359_784_594)
    keys = [key for _, key in ranked]
    assert keys == [key for _, key in original] and len(keys) == 337
    hazard = max(check.audit.exposure(sample.total())[0] for sample in hits)
    rate = check.audit.variance_rate()
    batches, loss = check.audit.packing(ranked, counts, hits, hazard, rate, True)
    assert loss <= 10 and (SIZE*rate).sqrt()/2+10 < DEBIT
    whole = np.array(list(accumulate(increase for _, increase in batches)), dtype=np.int64)
    assert whole[-1] == 1_844_326

    discounts = [HEIGHT-top-39 for _, top, _ in keys]
    levels = sorted(set(discounts))
    assert levels[0] > 0 and len(levels) == 60
    risk = 26*D(-27).exp()+D(-25).exp()+23*D(-32).exp()
    risk += 2*len(levels)*len(keys)*D(-36).exp()
    assert risk < D("1e-10")
    tall = np.zeros((len(levels), len(keys)), dtype=np.int64)
    short = np.zeros_like(tall)
    for i, level in enumerate(levels):
        size = first = second = excluded = estimate = 0
        for j, key in enumerate(keys):
            if discounts[j] >= level:
                size += counts[key]
                first += hits[0][key]
                second += hits[1][key]
                estimate = short_floor(size, min(first, second))
            else:
                excluded += counts[key]
            tall[i, j] = excluded
            short[i, j] = estimate
        assert size+excluded == SIZE
    return np.diff(levels, prepend=0), tall, whole, short


def build(paths):
    """Return exact integer credits for the 49 ticks, with 1360 as the ordinary case."""
    with localcontext(prec=72):
        increments, tall, whole, short = tables(paths)

    @cache
    def transferred(tick):
        assert 82*16 <= tick <= FINAL
        if tick == FINAL:
            return whole, short
        factor = 9997*FINAL
        return whole*factor//(10_000*tick), short*factor//(10_000*tick)

    @cache
    def credit(k, tick):
        assert 0 <= k <= check.audit.CAP
        all_jobs, short_jobs = transferred(tick)
        from_all = np.minimum(k, all_jobs)-tall
        from_short = np.minimum(k-tall, short_jobs)
        guaranteed = np.maximum(from_all, from_short).max(axis=1)
        return int(increments @ np.maximum(guaranteed-DEBIT, 0))

    return credit


def controls():
    """Enumerate price-ordered lists, all survival masks and every early stop."""
    lists = improvements = traps = 0
    for discounts in product((1, 2, 4), repeat=4):
        for mask in product((0, 1), repeat=4):
            survivors = [d for d, present in zip(discounts, mask, strict=True) if present]
            for k in range(1, 5):
                guaranteed = []
                for threshold in (1, 2, 4):
                    whole = short = tall = best_all = best_short = 0
                    for d, present in zip(discounts, mask, strict=True):
                        whole += present
                        if d >= threshold:
                            short += present
                        else:
                            tall += 1
                        best_all = max(best_all, min(k, whole)-tall)
                        best_short = max(best_short, min(k-tall, short))
                    guaranteed.append(max(best_all, best_short))
                    improvements += best_short > best_all
                    actual = sum(d >= threshold for d in survivors[:k])
                    assert guaranteed[-1] <= actual
                    traps += min(k, short) > actual
                offered = min(k, len(survivors))
                for taken in range(offered+1):
                    missing = offered-taken
                    bound = sum(width*max(0, count-missing)
                                for width, count in zip((1, 1, 2), guaranteed, strict=True))
                    assert bound <= sum(survivors[:taken])
                    lists += 1
    assert improvements and traps

    # On each two-point law, verify E min(k,X) >= min(k,E X)-sd(X)/2
    # exactly, and catch the invalid placement of the debit inside the minimum.
    laws = failures = 0
    for x, y, k in product(range(6), repeat=3):
        for a in (1, 2, 3):
            b = 4-a
            total = a*x+b*y
            actual = a*min(k, x)+b*min(k, y)
            gap = min(4*k, total)-actual
            assert gap >= 0 and 4*gap**2 <= a*b*(x-y)**2
            failures += actual < 4*k and 4*(total-actual)**2 > a*b*(x-y)**2
            laws += 1
    assert failures and upper(0) == 36 and short_floor(0, 0) == 0
    print("Finite lists, subset improvements, missed tall debits, laws, misplaced debits",
          lists, improvements, traps, laws, failures)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the finite checks")
    controls()
