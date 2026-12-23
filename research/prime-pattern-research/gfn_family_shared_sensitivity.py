"""Price four protected spans at changed operation rates using only published counts."""

from dataclasses import dataclass
from fractions import Fraction as F
from functools import cache
from math import ceil

import gfn_family_intervals as fees
import gfn_family_shared as shared
import gfn_family_shared_audit as audit
from gfn_family_spacing import BASE, COMMON, CUT, FIRST, price
from gfn_joint_rows import maximum_correction
from gfn_rectangular_stream import COMPARE, CONVERT, PRODUCT, SECOND, SPAN, SQUARE
from gfn_warp_checks import inherited, runs


MS = 10**6
YEAR = 31_557_600 * SECOND
BASELINE = fees.PLANS[1]
JOBS = 1_582_593
GRANTS = 3_189_459
GROUPS = JOBS * (COMMON // 4)
REPEATS = 289
OLD_YEARS = F("93490.705158")
GAIN = F("288.850271")
PREMIUM = F(21, 20)
DRAW, PUBLISH = (int(x * MS) for x in fees.boundary(5))
PLAIN = inherited(False)
REPEAT = ceil(F(audit.repeat_seconds()) * SECOND)
GROUP_CREDIT = audit.group_ns()


@dataclass(frozen=True)
class Rates:
    square: int
    product: int

    def loaded(self, plan):
        return (plan.loaded + (self.square - SQUARE) * plan.squares
                + (self.product - PRODUCT) * plan.products)

    def cap(self, length):
        """Original plain-tail bound with each right-hand row rounded up in ns."""
        j = (length - 1) // fees.PLAIN
        ns = (10 * SECOND + (j + 3071) * self.square + (2*j - 1) * self.product
              + (j + 2) * CONVERT + 3 * COMPARE)
        unit = max(F(self.square, 2), F(self.product, 3))
        return ns + ceil(213 * unit) + ceil((210 + 2*j) * unit)

    def classes(self):
        mixed = self.loaded(BASE)
        plain = self.loaded(PLAIN)
        split = max(plain + self.cap(fees.TAIL), 2 * self.cap((SPAN + fees.PLAIN + 1) // 2))
        for b, tail in ((316, self.cap(SPAN)), (317, split)):
            for shift in fees.menu.SHIFTS:
                h = b - 2*shift + 1
                yield h*mixed + (316-h)*plain + tail

    def retry(self):
        return 1000 * ceil(F(max(self.loaded(BASE), self.cap(SPAN)), 1000))

    def initial(self):
        return 1000 * ceil(F(316*self.loaded(BASE) + 2*self.cap(SPAN), 1000))

    def votes(self):
        return max(1, ceil(F(15*self.product + 10*CONVERT + 5*COMPARE, SECOND)))

    @cache
    def mask(self, length):
        if not length:
            return 0
        return min((w-1)*self.square + count*self.product for w, count, _ in runs(length))


OLD = Rates(SQUARE, PRODUCT)


def schedule(rate, width):
    """Return group credit and diagnostic seconds for aligned, saturated checks."""
    assert width % CUT == 0
    first, n, shift = shared.shape(width)
    assert first >= 29
    local = maximum_correction(width, 0, first, n).bit_length() - 1
    weighted = maximum_correction(width, 1, first, n).bit_length() - 1
    assert local >= width and weighted >= max(width, shift)
    local_ns = local*rate.square + rate.mask(width) + rate.product
    weighted_ns = weighted*rate.square + rate.mask(width-1) + rate.product
    separate = rate.mask(width-1) + rate.mask(shift)
    overlap = rate.mask(min(width, shift)-1) + rate.mask(abs(width-shift)) + 2*rate.product
    joint = (weighted+2)*rate.square + 6*rate.product + min(separate, overlap)
    prefix = (10*SECOND + (n-1)*rate.square + (2*n-1)*rate.product + 3*COMPARE
              + (n+2)*(CONVERT+PUBLISH) + (n+1)*DRAW)
    loss = max(0, first-FIRST) * (fees.menu.MIXED-fees.prior.RATE) * MS
    old = rate.loaded(BASE) + (BASE.exports-1)*DRAW + BASE.exports*PUBLISH
    stage = 3*SECOND + 48*rate.product
    credit = 4*(old-prefix-local_ns-loss) - joint - stage
    diagnosis = max(120, 20 + ceil(F(4*weighted_ns, SECOND)))
    return credit, diagnosis


def contribution(credit, diagnosis):
    return GROUPS*credit - GRANTS*diagnosis*SECOND


def fixed(rate):
    """Reprice the fixed 3102 shape with its original cache choices."""
    ds, dp = rate.square-SQUARE, rate.product-PRODUCT
    group = 798*ds + 2566*dp
    diagnosis = max(120, 20 + ceil(F(4*(3500*rate.square+61*rate.product), SECOND)))
    retry = rate.retry() - OLD.retry()
    repeat = REPEAT + rate.initial() - OLD.initial() + 21*retry
    over = max(0, repeat - 2_400_000*SECOND)
    credit = GROUPS*group - GRANTS*(diagnosis-120 + rate.votes()-1)*SECOND
    credit -= PREMIUM*(GRANTS-BASELINE.grants)*retry + REPEATS*over
    changes = [a-b for a, b in zip(rate.classes(), OLD.classes(), strict=True)]
    low, high = min(changes), max(changes)
    costs = [OLD_YEARS + (BASELINE.jobs*z + PREMIUM*BASELINE.grants*retry)/YEAR
             for z in (low, high)]
    savings = [GAIN + (credit - (JOBS-BASELINE.jobs)*z)/YEAR for z in (high, low)]
    fixed_fee = GRANTS*(diagnosis + rate.votes() - 121)*SECOND + REPEATS*over
    grouped = [OLD_YEARS - GAIN + (JOBS*z + PREMIUM*GRANTS*retry + fixed_fee
                                 - GROUPS*group)/YEAR for z in (low, high)]
    assert grouped == [costs[0]-savings[1], costs[1]-savings[0]]
    same = contribution(GROUP_CREDIT + group, diagnosis)
    return costs, savings, grouped, same, diagnosis, repeat


def matched(rate):
    costs, savings, _, same, diagnosis, repeat = fixed(rate)
    best, spacing = max((contribution(*schedule(rate, w)), w) for w in widths())
    assert best >= same
    extra = F(best-same, YEAR)
    print("S P ms", rate.square/MS, rate.product/MS,
          "old years", *(round(float(x), 6) for x in costs),
          "fixed gain", *(round(float(x), 6) for x in savings),
          "diag/vote/repeat s", diagnosis, rate.votes(), round(repeat/SECOND, 4),
          "aligned width, gain over fixed", spacing, round(float(extra), 6))


def ceiling():
    """Last ns at which each grouped total bound beats the historical model."""
    for side, tolerance in ((1, F(1, 10**6)), (0, -F(1, 10**6))):
        def cheaper(s):
            grouped = fixed(Rates(s, ceil(F(3*s, 2))))[2]
            return grouped[side] + tolerance < OLD_YEARS

        low, high = 9*MS, 12*MS
        assert cheaper(low) and not cheaper(high)
        while low + 1 < high:
            middle = (low+high)//2
            if cheaper(middle):
                low = middle
            else:
                high = middle
        print("Grouped total endpoint, last below and first above, S ns", side, low, high)


def widths():
    for w in range(ceil(F(1536, CUT))*CUT, shared.STOP, CUT):
        if shared.shape(w)[0] >= 29:
            yield w


def isolated():
    """Independent adjudication alone, then only the 3534-square shared scan."""
    for square in (42_486_193, 43_646_665):
        delta = F(11, 10)*(332_824_911*(square-SQUARE)-27_564_743*12_741_798)
        print("Adjudication alone, S ms, individual and grouped years added, saving",
              square/MS, *(round(float(k*delta/YEAR), 6) for k in (164, 88)),
              round(float(GAIN+76*delta/YEAR), 6))
    slack = GAIN*YEAR/GROUPS
    price_limit = 3534*SQUARE + 78*PRODUCT + slack
    print("Selective scan, extra s, total s, S ms at fixed P, S ms with P=1.5S",
          float(slack/SECOND), float(price_limit/SECOND),
          float((price_limit-78*PRODUCT)/(3534*MS)), float(price_limit/(3651*MS)))
    image = 12 * 4 * 2**21
    carry = 2 * (image + 13 * 8 * 2**21)
    for extra in (0, carry):
        # 22 forward, 22 inverse passes. A product has two forward transforms.
        square = F((90*image+extra)*SECOND, 320*10**9)
        product = F((135*image+extra)*SECOND, 320*10**9)
        scan = 3534*square + 78*product
        print("No cache, carry bytes, S/P ms, scan s, selective saving years",
              extra, float(square/MS), float(product/MS), float(scan/SECOND),
              round(float((price_limit-scan)*GROUPS/YEAR), 6))


def main():
    assert BASELINE.jobs == 1_582_313 and BASELINE.grants == 3_152_037
    before = fees.coverage.deadlines(BASELINE.jobs, BASELINE.rank)
    after = fees.coverage.deadlines(JOBS, BASELINE.rank)
    assert before[:-1] == after[:-1] and before[-1][1] == after[-1][1]
    assert after[-1][0] - before[-1][0] == 280
    assert OLD.initial() == fees.OLD_CHECK_NS and OLD.retry() == 58_055_971_000
    assert OLD.loaded(BASE) + 662*DRAW + 663*PUBLISH == price(BASE).cost
    for length in (SPAN, fees.TAIL, (SPAN + fees.PLAIN + 1)//2):
        assert OLD.cap(length) == fees.plain_cap(length)
    for w in widths():
        assert schedule(OLD, w) == (shared.saving(w, 4), shared.diagnosis(w, 4))
    assert schedule(OLD, 3102) == (GROUP_CREDIT, 120)
    print("Matched historical group credits", len(list(widths())), GROUP_CREDIT)
    matched(OLD)
    for s in (7_000_000, 9_000_000, 12_000_000, 42_486_193, 43_646_665):
        matched(Rates(s, ceil(F(3*s, 2))))
        matched(Rates(s, ceil(F(s*PRODUCT, SQUARE))))
        if s >= 42_000_000:
            matched(Rates(s, PRODUCT))
    ceiling()
    isolated()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable price checks")
    main()
