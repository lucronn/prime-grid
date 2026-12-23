"""Validate a paired sign bound for the 79–82 and 79–83 bit shared GFN screens."""

from contextlib import redirect_stdout
from dataclasses import dataclass
from decimal import Decimal as D, ROUND_FLOOR, localcontext
from hashlib import sha256
from itertools import product
from math import gcd
from random import Random

from flint import fmpz
import gmpy2 as mp
import numpy as np

import gfn_progression_marks as marks
import gfn_progression_price as prices


START = 1 << 55
WHEEL = 15_015
BLOCKS = START//WHEEL
TOTIENT = 5760
with localcontext() as constants:
    constants.prec = 60
    NORMALIZER = D(4*BLOCKS*TOTIENT)/START
TRIALS = 524_288
ROWS = 16_384
PAIRS = 65_536
RISK = D("1e-9")
LIMIT = D(".05")
OLD_DEBIT = D("4.4e-9")
WORST = D(".278581776")/(1 << 22)
POPULATION = marks.POPULATION
DEPTHS = marks.DEPTHS


@dataclass(frozen=True)
class Sample:
    bits: int
    accepted: int
    deficit: int
    maximum: int
    positive: int


OBSERVED = {
    82: Sample(82, 25_183, 1_029_059, 695, 4_158_520),
    83: Sample(83, 33_424, 1_171_370, 682, 4_804_396),
}


def positions():
    offsets = []
    for j in range(4):
        base = START << j
        good = [r for r in range(WHEEL) if gcd(((base+r) << 24)+1, WHEEL) == 1]
        assert len(good) == TOTIENT
        offsets.append(good)
    rng = Random(202612215160)
    accepted = []
    for _ in range(TRIALS):
        j = rng.randrange(4)
        start = START << j
        k = start+WHEEL*rng.randrange(BLOCKS << j)+rng.choice(offsets[j])
        assert start <= k < 2*start
        if rng.randrange(k) < start and fmpz((k << 24)+1).is_prime():
            accepted.append(k)
    return np.asarray(accepted, dtype="<u8")


def mismatch_masks(rows, ks):
    target = marks.packed(ks & 1)
    signs = {2: 0}
    masks = []
    for i, d in enumerate(rows):
        bits = target
        for p, e in fmpz(d).factor():
            if e % 2:
                p = int(p)
                if p not in signs:
                    signs[p] = marks.negatives(p, ks)
                bits ^= signs[p]
        checks = range(len(ks)) if i in (0, ROWS-1) else (i % len(ks),)
        for j in checks:
            k = int(ks[j])
            mismatch = mp.jacobi(d, (k << 24)+1) != 1-2*(k & 1)
            assert mismatch == bool((bits >> j) & 1)
        masks.append(bits)
    print("Direct Jacobi comparisons", 2*len(ks)+len(masks)-2)
    return masks


def measure():
    with redirect_stdout(None):
        live = marks.census()
    ranks = np.random.default_rng(202612215161).integers(0, POPULATION, ROWS, dtype="<u4")
    rows = live[ranks]
    del live
    ks = positions()
    pairs = np.random.default_rng(202612215162).integers(0, ROWS, (PAIRS, 2), dtype="<u4")
    for tag, data in (("ranks", ranks), ("rows", rows), ("positions", ks), ("pairs", pairs)):
        print(tag, sha256(data.tobytes()).hexdigest())
    masks = mismatch_masks(rows.tolist(), ks)
    result = []
    for bits in DEPTHS:
        mask = marks.packed(ks < 1 << (bits-24))
        m = mask.bit_count()
        losses = [max(0, 2*(row & mask).bit_count()-m) for row in masks]
        positive = 0
        for i, j in pairs.tolist():
            distance = ((masks[i] ^ masks[j]) & mask).bit_count()
            positive += max(0, m-2*distance)
        sample = Sample(bits, m, sum(losses), max(losses), positive)
        print(sample)
        result.append(sample)
    return result


def kl_endpoint(n, mean, upper, risk=RISK):
    """Invert a one-sided bounded-mean Chernoff tail on a trillionth grid."""
    assert 0 < mean < 1
    scale = 10**12
    limit = -risk.ln()+D("1e-40")

    def excluded(i):
        p = D(i)/scale
        divergence = mean*(mean/p).ln()+(1-mean)*((1-mean)/(1-p)).ln()
        return n*divergence > limit

    outside = scale-1 if upper else 1
    inside = round(mean*scale)
    assert excluded(outside) and not excluded(inside)
    while abs(outside-inside) > 1:
        mid = (outside+inside)//2
        if excluded(mid):
            outside = mid
        else:
            inside = mid
    return D(outside)/scale


def joint_penalty(sample, slope, variance):
    m = sample.accepted
    rate = (1-(-LIMIT*m*slope/ROWS).exp())/LIMIT
    assert 0 < slope < 2 and 0 < rate < 2
    phi = -4*((1-slope/2).ln()+slope/2)
    observed = D(sample.deficit)/(2*ROWS*m)
    assert 0 <= observed <= D(sample.maximum)/(2*m) < LIMIT
    charge = m*(slope*observed+phi*variance)-RISK.ln()
    return rate, charge


@dataclass(frozen=True)
class Certificate:
    probability: D
    shortfall: D
    intercept: D
    slope: D

    def lower(self, n, joint):
        def bound(a):
            p = self.probability
            if joint:
                p = max(p, self.intercept+self.slope*a)
            assert 0 < p < 1 and 0 < 1-2*POPULATION*a/n <= 1
            return (1-(-NORMALIZER*p/2).exp())*(1-2*POPULATION*a/n)

        grid = [D(0), self.shortfall]
        crossing = (self.probability-self.intercept)/self.slope
        if joint and 0 < crossing < self.shortfall:
            grid.append(crossing)
        removal = min(map(bound, grid))
        return removal.quantize(D("1e-12"), rounding=ROUND_FLOOR)


def certificate(sample):
    m = sample.accepted
    limit = D(sample.maximum)/(2*m)+((ROWS/RISK).ln()/(2*m)).sqrt()
    assert limit <= LIMIT
    probability = kl_endpoint(TRIALS, D(m)/TRIALS, False)
    variance = kl_endpoint(PAIRS, D(sample.positive)/(PAIRS*m), True)/4
    slope = min(D(".9"), D("1.95")*ROWS/m)
    rate, charge = joint_penalty(sample, slope, variance)
    shortfall = (1-(-charge/ROWS).exp())/rate+D("1e-40")
    print("Depth, H lower, max upper, second moment upper, A upper", sample.bits,
          *(round(x, 12) for x in (NORMALIZER*probability, limit, variance, shortfall)))

    # The supplementary product trades off uncertainty in mass and signs.
    slope = min({82: D(".13"), 83: D(".15")}[sample.bits], D("1.95")*ROWS/m)
    rate, charge = joint_penalty(sample, slope, variance)
    alternative = 2*(D(sample.bits)/79).ln()/NORMALIZER
    likelihood = m*(alternative/probability).ln()
    likelihood += (TRIALS-m)*((1-alternative)/(1-probability)).ln()
    gradient = m/probability-(TRIALS-m)/(1-probability)
    assert gradient > 0 and 0 < alternative < 1
    intercept = probability+(likelihood-charge)/gradient-D("1e-40")
    slope = ROWS*rate/gradient-D("1e-40")
    print("Affine lower intercept and slope", round(intercept, 12), round(slope, 12))
    return Certificate(probability, shortfall, intercept, slope)


def controls():
    # Every rectangular sign array on three rows and four columns. Repeat
    # the pair and clipping argument even for weights unrelated to the rows.
    choices = list(product((0, 1), repeat=3))
    checks = 0
    for entries in product((-1, 1), repeat=12):
        rows = [entries[i:i+4] for i in range(0, 12, 4)]
        gram = sum(max(0, sum(x*y for x, y in zip(a, b, strict=True)))
                   for a in rows for b in rows)
        deficit = sum(max(0, sum(row)) for row in rows)
        for weights in choices:
            scores = [sum(x*w for x, w in zip(col, weights, strict=True))
                      for col in zip(*rows, strict=True)]
            assert sum(scores) <= deficit and sum(x*x for x in scores) <= gram
            checks += 1
    print("Exhaustive moment comparisons", checks)


def price(samples):
    assert samples == list(OBSERVED.values())
    certificates = {sample.bits: certificate(sample) for sample in samples}
    previous_caps = {D(1): (1_604_290, 1_586_684), D(".99"): (1_620_499, 1_602_701)}
    with redirect_stdout(None):
        bill = prices.tariff(4, prices.carry.prices())
    for density, (reference, rows) in prices.plans().items():
        original = rows[0]
        n = original.jobs
        for i, bits in enumerate(DEPTHS):
            old, _ = prices.survivor_cap(n, marks.clipped_bound(bits, n))
            assert old == previous_caps[density][i]
            for joint in (False, True):
                debit = OLD_DEBIT+len(DEPTHS)*((4+int(joint))*RISK+2*prices.CAP_RISK)
                score = original.score-debit
                assert original.below < prices.budget.FLOOR <= score
                removal = certificates[bits].lower(n, joint)
                cap, risk = prices.survivor_cap(n, removal)
                assert risk < prices.CAP_RISK

                def core(count):
                    blocks, _ = prices.valuation_limits(prices.prior.phase.HIST, count)
                    assert blocks == 4*count-879_313
                    return bill.total(count, original.retries, 0, blocks, prices.MIXED)-bill.screen

                print("Density, bits, joint, score, removal, cap, change", density, bits, joint,
                      round(score, 14), removal, cap, old-cap)
                for premium in (D("1.25"), D("2.50")):
                    screen = prices.screen_prices({b: premium*WORST for b in prices.BANDS})[bits]
                    prior = core(old)+screen
                    total = core(cap)+screen
                    gain = 100*(1-total/prior)
                    print("Price, previous, total, delta %, overall %, overall speed", premium,
                          *(round(x, 6) for x in (prior, total, gain, 100*(1-total/reference),
                                                  reference/total)))
                    if (bits, premium) == (83, D("1.25")):
                        assert gain >= D(".20")
                    if (bits, premium) == (82, D("2.50")):
                        assert gain > 0


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all moment and price checks")
    with localcontext() as context:
        context.prec = 60
        controls()
        price(measure())
