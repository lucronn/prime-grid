"""A joint, aggregate-supply guarantee for the least expensive deep survivors."""

from bisect import bisect_left
from contextlib import redirect_stdout
from dataclasses import dataclass
from decimal import Decimal as D, ROUND_CEILING, localcontext
from hashlib import sha256
from itertools import accumulate, product
from math import exp2, isqrt

import numpy as np

import gfn_clipped_pool as pool
import gfn_clipped_recovery as recovery
import gfn_doubled_order as grid
from gfn_bases import DEBIT, FLOOR, YEAR
from gfn_doubled_screen import SAMPLING_RISK
from gfn_joint_quota import Terms
from gfn_rectangle import HEIGHT, width
from gfn_witness_budget import two_term_rates


SCREEN = D("2727.50069602")
EXTRA = grid.DEBIT+pool.LOOKUP_RISK+SAMPLING_RISK
DENOM = 64
VAL_COUNTS = [1686265, 1652953, 1189106, 773949, 473096, 278737, 159002,
              90288, 49502, 27755, 14177, 8066, 4460, 2081, 988, 454, 1226,
              607, 295, 148, 71, 36, 17, 9, 4, 1, 0, 0, 1]


def cuts(mixed, unit):
    """Largest D saving at least j units, with directed width checks on both sides."""
    boundaries = []
    for j in range(1, 1000):
        steps = int((j*unit/mixed).to_integral_value(rounding=ROUND_CEILING))
        limit = HEIGHT-steps
        assert (steps-1)*mixed < j*unit <= steps*mixed
        # A float only proposes the boundary. MPFR must certify both adjacent integers.
        d = int(exp2(limit/grid.L-grid.SHIFT))
        assert width(d*d, 2, 2*grid.SHIFT) <= limit < width((d+1)**2, 2, 2*grid.SHIFT)
        if d < grid.LOW:
            break
        boundaries.append(d)
    assert len(boundaries) == 249 and boundaries[0] < grid.HIGH
    print("Boundaries, upper and lower triples", len(boundaries), boundaries[:3], boundaries[-3:])
    return np.array(boundaries[::-1], dtype="<u4")


def histogram(mixed, unit):
    stops = cuts(mixed, unit)
    values = grid.survivors()
    digest = sha256()
    bins = np.zeros(2002, dtype="<i8")
    length_only = np.zeros(len(stops)+1, dtype="<i8")
    valuations = np.zeros(len(VAL_COUNTS), dtype="<i8")
    for start in range(0, len(values), 65536):
        batch = values[start:start+65536]
        a = np.bitwise_count((batch & -batch)-1)
        valuations += np.bincount(a, minlength=len(valuations))
        tier = stops.searchsorted(batch, side="left")
        length_only += np.bincount(tier, minlength=len(length_only))
        discount = len(stops)-tier
        costs = a.astype(np.int32)*DENOM-discount
        digest.update(costs.astype("<i2").tobytes())
        bins += np.bincount(costs+len(stops), minlength=len(bins))
    assert digest.hexdigest() == "b5d3f429e67a9529757bced0fbf2c4b756d2cbef2586eeae95d36dd47164e351"
    assert valuations.tolist() == VAL_COUNTS
    assert sha256(bins.tobytes()).hexdigest() == (
        "5468d8e2fce194f73395ece639af463ba2aa2095831b995bf5ef2d23f82a3ee2")
    print("Live, occupied, total signed units", bins.sum(), np.count_nonzero(bins),
          bins @ (np.arange(len(bins))-len(stops)))
    return bins.tolist(), length_only.tolist(), len(stops)


@dataclass(frozen=True)
class Prices:
    minimum: D
    step: D
    counts: tuple

    @classmethod
    def from_histogram(cls, minimum, step, bins):
        # One count for each level strictly above the minimum, in descending count order.
        counts = []
        remaining = sum(bins)
        for size in bins[:-1]:
            remaining -= size
            counts.append(remaining)
        return cls(minimum, step, tuple(counts))

    def bill(self, n, s):
        """Worst price of n jobs for s survivors, padding to n at maximum price if short."""
        units = sum(min(n, max(0, c+n-s)) for c in self.counts)
        return n*self.minimum+self.step*units

    def allowance(self, n, center, pivot):
        """Maximize each affine excess minus the shortage quadratic over real s."""
        assert n <= center <= pivot and n < pivot
        correction = D(0)
        slope = level_sum = 0
        for c in self.counts:
            if c >= center:
                continue
            level_sum += min(center, c+n)
            slope += 1
            tangent = self.step*(level_sum-slope*pivot)
            peak = self.minimum+tangent+(self.step*slope)**2*(pivot-n)/self.minimum
            correction = max(correction, peak)
        return pool.upward(correction)

    def exact(self, n, pivot, population):
        """Minimum hard budget enforcing the fixed pointwise loss bound."""
        levels = self.counts[::-1]
        cumulative = list(accumulate(levels, initial=0))

        def top_units(size):
            split = bisect_left(levels, size)
            return cumulative[split]+size*(len(levels)-split)

        best = D(0)
        binding = None
        worst = self.bill(n, n)
        scale = 4*(pivot-n)
        for missed in range(n):
            if worst-missed*self.minimum <= best:
                break
            s = max(0, pivot-isqrt(scale*(missed+1)-1))
            if s > population or (pivot-s)**2//scale != missed:
                continue
            jobs = n-missed
            assert s >= jobs
            cost = jobs*self.minimum+(top_units(s)-top_units(s-jobs))*self.step
            if cost > best:
                best, binding = cost, (s, missed)
        return best, binding


def controls():
    cases = unsafe = 0
    for items in ((4, 4, 4, 5, 8, 9, 9), (2, 3, 7, 8, 9, 12), (1, 1, 3, 3, 5, 5)):
        bins = [items.count(i) for i in range(min(items), max(items)+1)]
        menu = Prices.from_histogram(D(min(items)), D(1), bins)
        for n in range(1, len(items)):
            for center in range(n+1, len(items)+1):
                normal = menu.bill(n, center)
                for a in (center, center+1, center+3):
                    budget = normal+menu.allowance(n, center, a)
                    minimum, _ = menu.exact(n, a, len(items))
                    brute = 0
                    for flags in product((0, 1), repeat=len(items)):
                        actual = [v for v, f in zip(items, flags, strict=True) if f]
                        s = len(actual)
                        required = max(0, n-(a-s)**2//(4*(a-n)))
                        assert required <= s
                        brute = max(brute, sum(actual[:required]))
                        k = min(n, s)
                        assert sum(actual[:k]) <= menu.bill(n, s)
                        while k and sum(actual[:k]) > budget:
                            k -= 1
                        assert 4*(a-n)*(n-k) <= (a-s)**2
                        while k and sum(actual[:k]) > normal:
                            k -= 1
                        unsafe += 4*(a-n)*(n-k) > (a-s)**2
                        cases += 1
                    assert brute == minimum <= budget
    assert unsafe
    print("Exhaustive budget controls, failures without allowance", cases, unsafe)


def score(n, law):
    mean = D(str(law.supply))*grid.LIVE*32/79
    variance = law.spread*mean
    pivot = n+round(((mean-n)**2+variance).sqrt())
    loss = ((mean-pivot)**2+variance)/(4*(pivot-n))
    probability = D("1.781072417990198")*D(str(law.rate))*79/HEIGHT
    result = (1-(1-probability)**n)*(1-loss/n)-law.debits*DEBIT-EXTRA
    return result, int(mean), pivot, loss


def check_pressure(n):
    retries = pool.retry_limit(n, reserved=7*grid.SLOTS)
    risk = D(0)
    for rate, severity in ((pool.ONE, 1), (pool.TWO, 2)):
        prime, quarantine, _, overflow = recovery.pressure(n, retries, grid.SLOTS, rate, severity)
        risk = max(risk, prime+quarantine+overflow)
    assert risk < pool.RISK
    print("Retries, pressure", retries, float(risk))
    return retries


def price():
    with redirect_stdout(None):
        initial, retry, fixed, _, _, difference, _ = grid.prices()
        mixed, plain = two_term_rates()
    assert plain-mixed == difference
    premium = grid.L*difference
    unit = premium/DENOM
    bins, length_only, offset = histogram(mixed, unit)
    valuation = Prices.from_histogram(initial, premium, VAL_COUNTS)
    joint = Prices.from_histogram(initial-unit*offset, unit, bins)
    equal_initial = initial-grid.PLAIN*difference
    equal = Prices.from_histogram(equal_initial-unit*offset, unit, length_only)
    for law, previous in ((Terms(), D("110691.44553102")), (pool.STRESS, D("111795.63853347"))):
        n = grid.rectangle.quota(79, law, grid.LIVE, extra_debit=EXTRA)[0]
        before = score(n-1, law)[0]
        result, center, a, loss = score(n, law)
        assert before < FLOOR <= result
        retries = check_pressure(n)
        other = fixed+retry*retries+SCREEN*YEAR
        baseline = (valuation.bill(n, n)+other)/YEAR
        assert abs(baseline-previous) < D("1e-7")
        # At this s the quadratic requires all n jobs on every possible survivor set.
        critical = a-isqrt(4*(a-n)-1)
        assert n <= critical < center and (a-critical)**2 < 4*(a-n) <= (a-critical+1)**2
        print("Quota, center, pivot, compulsory count, loss, scores, baseline", n, center, a,
              critical, round(loss, 8), round(before, 13), round(result, 13), round(baseline, 8))
        for label, prices in (("Valuation", valuation), ("Joint", joint)):
            extra = prices.allowance(n, center, a)
            raw = prices.bill(n, center)
            exact, binding = prices.exact(n, a, grid.LIVE)
            budget = pool.upward(exact)
            lower = prices.bill(n, critical)
            worst = prices.bill(n, n)
            assert raw < lower <= exact <= raw+extra < worst
            assert prices.bill(n-binding[1], binding[0]) == exact
            print("Binding (survivors, missed), seconds, analytic excess over exact years",
                  binding, budget, round((raw+extra-exact)/YEAR, 8))
            years = (budget+other+3600)/YEAR
            gain = baseline-years
            print(label, "worst, center, supplement, lower gap, budget, gain, %, speedup, total",
                  *(round(x, 8) for x in ((worst+other+3600)/YEAR, (raw+other+3600)/YEAR,
                    extra/YEAR, (budget-lower)/YEAR, budget/YEAR, gain,
                    100*gain/baseline, baseline/years, years)))
            if label == "Joint":
                assert gain > 100
                print("Sorting gain, max rounding overhead, aggregate coverage gap",
                      round((worst-budget)/YEAR, 8), round(n*unit/YEAR, 8), round((budget-lower)/YEAR, 8))
        equal_budget, binding = equal.exact(n, a, grid.LIVE)
        old_equal = (equal_initial*n+other)/YEAR
        new_equal = (pool.upward(equal_budget)+other+3600)/YEAR
        print("Equal phase prices, binding, prior, ordered, saving, percent, ratio", binding,
              *(round(v, 8) for v in (old_equal, new_equal, old_equal-new_equal,
                                      100*(1-new_equal/old_equal), old_equal/new_equal)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    with localcontext() as context:
        context.prec = 55
        controls()
        price()
