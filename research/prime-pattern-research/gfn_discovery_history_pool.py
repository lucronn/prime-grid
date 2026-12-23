"""Price a mixed order using pooled retention and within-pool pairs of reports."""

from argparse import ArgumentParser
from dataclasses import dataclass
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
from itertools import product
from pathlib import Path

import gfn_discovery_history_support_price as price


MEAN = 12*price.RANK//25
GAP = 6000
CAP = MEAN-GAP
DISTANCE = 4400
MAXIMUM = 4
DIGEST = "a4576f2f0bd299b08645c63252c5af23ff6f93547415ed9ac4139dc7a841e855"


def excess(distance):
    assert distance**4 >= price.blocks.MOMENT
    value = 27*price.blocks.MOMENT/(256*distance**3)
    return D(value.numerator)/value.denominator


def draws(k, count, f, target):
    """Nested high and low counts. Each group uses a uniform permutation."""
    high = int(f*count)
    low = count-high
    upper = min(high, max(k-low, int(f*target)))
    return upper, min(k, count)-upper


def check_draws():
    trials = 0
    for f, count, cap, tilt in product((F(1, 4), F(1, 2), F(5, 6)),
                                       range(34), range(1, 25), (0, F(17, 3), 100)):
        high = int(f*count)
        last = (0, 0)
        for k in range(1, cap+1):
            y = min(cap, k/f, k+(1-f)*tilt)
            other = (k-f*y)/(1-f)
            x, z = draws(k, count, f, y)
            assert 0 <= x <= high and 0 <= z <= count-high
            assert x+z == min(k, count)
            assert x >= last[0] and z >= last[1]
            for size, take, share, planned in ((high, x, f, y), (count-high, z, 1-f, other)):
                if size:
                    assert F(count*take, size) >= min(count, planned)-1/share
            last = x, z
            trials += 1
    print("Small integer schedules", trials)


@dataclass(frozen=True)
class Plan:
    full: D
    spread: D
    slope: D
    bonus: D
    loss: D
    high: int

    def allowed_loss(self, required):
        left = ((self.full-self.loss-required)*(MEAN-DISTANCE)
                - self.spread*excess(DISTANCE))/MEAN
        return min(left, self.slope, self.bonus*(MEAN-DISTANCE)/price.RANK)

    def value(self, retention, pair):
        assert 0 <= retention <= 1 and 1-retention <= pair <= 1
        charge = (1-retention)*(self.slope+(self.spread-self.slope)*pair)
        assert charge <= self.slope
        assert self.bonus*(MEAN-DISTANCE) >= charge*price.RANK
        penalty = (MEAN*charge+self.spread*excess(DISTANCE))/(MEAN-DISTANCE)
        return self.full-self.loss-penalty

    def pair_limit(self, required, retention):
        return (self.allowed_loss(required)/(1-retention)-self.slope)/(self.spread-self.slope)


@cache
def schedule(n, f, design, hazard):
    assert 0 < f <= design < 1 and n <= CAP
    p = 1-(-hazard).exp()
    tilt = (design*(1-f)/(f*(1-design))).ln()/p
    full = spread = slope = bonus = D(0)
    for k, weight in price.weights(n):
        y1 = min(D(CAP), k/f, k+(1-f)*tilt)
        y0 = (k-f*y1)/(1-f)
        assert -D("1e-53") <= y0 <= y1 <= CAP
        y0 = max(0, y0)
        miss = (-p*y1).exp()
        full += weight*(1-miss)
        spread += weight*((-p*y0).exp()-miss)
        slope += weight*p*(y1-y0)*miss
        bonus += weight*(miss-miss**MAXIMUM)/(MAXIMUM-1)
    assert 0 < slope <= spread
    assert abs(6*f-5) < D("1e-60")
    top = min(5*CAP//6, n, (5*n+int(5*tilt/6))//6)
    loss = excess(GAP)/CAP+MAXIMUM*p/min(f, 1-f)
    return Plan(full, spread, slope, bonus, loss, top)


def check_laws(n, q, pair, h):
    """Price adverse correlations directly, using actual integer draws."""
    f = D(5)/6
    p = 1-(-h).exp()
    plan = schedule(n, f, q, h)
    floor = plan.value(q, pair)
    offset = int((q/(5*(1-q))).ln()*5/(6*p))

    def states(count):
        high = 5*count//6
        low = count-high
        prefix = []
        for k, weight in price.weights(n):
            target = min(5*CAP//6, k, (5*k+offset)//6)
            take = min(high, max(k-low, target))
            assert 0 <= take <= high and 0 <= k-take <= low
            prefix.append((take, k-take, weight))
        for scale, v in product((1, 2, 4), map(D, ("0", ".02", ".08", ".123", ".3", "1"))):
            mass = count*scale
            a = 1-p*mass*(1-v)/high
            b = 1-p*mass*v/low
            assert min(a, b) > 0
            actual = sum(w*(1-a**i*b**j) for i, j, w in prefix)
            yield mass*(1-q-v), mass*v*(pair-v), actual

    passed = adverse = 0
    for mean in (MEAN, MEAN+80_000, price.RANK-6000):
        for eighths in (1, 2, 4, 6, 7):
            c1, c2 = mean-680*eighths, mean+680*(8-eighths)
            fourth = F((8-eighths)*(mean-c1)**4+eighths*(c2-mean)**4, 8)
            assert fourth <= price.blocks.MOMENT
            for left, right in product(states(c1), states(c2)):
                share, pairs, score = ((8-eighths)*x+eighths*y
                                       for x, y in zip(left, right, strict=True))
                if share >= 0 and pairs >= 0:
                    assert score >= 8*floor
                    passed += 1
                    adverse += min(left[0], right[0]) < 0
    assert adverse > 0
    print("Two-pool laws, including a below-average state", passed, adverse)


def pair_data(path):
    raw = path.read_bytes()
    assert sha256(raw).hexdigest() == DIGEST
    blocks = [list(map(int, row.split())) for row in raw.splitlines()]
    assert len(blocks) == 48 and all(len(row) == 10 for row in blocks)
    total = sum(r[4] for r in blocks)
    assert total == 309
    for j, name in enumerate(("priority", "score", "extension", "extension plus score")):
        pairs = [(row[4], row[4]-row[5+j]) for row in blocks]
        misses = sum(m for _, m in pairs)
        eligible = sum(m for count, m in pairs if count >= 2)
        again = sum(F(m*(m-1), count-1) for count, m in pairs if count >= 2)
        direct = sum(F(int(a < m and b < m), count-1)
                     for count, m in pairs for a in range(count)
                     for b in range(count) if a != b)
        assert direct == again
        print("Historical", name, "reports, misses, eligible, conditional miss",
              total, misses, eligible, round(float(again/eligible), 8))


def evaluate():
    check_draws()
    h, target, debit = price.reference()
    required = target+debit
    f = D(5)/6
    strong = D(11)/12
    ends = price.tariff()
    print("Mean floor and fourth moment", MEAN, float(price.blocks.MOMENT))
    print("Excess bounds at stock and calibration", excess(GAP), excess(DISTANCE))
    for saving in (1, 5):
        limit = price.REFERENCE*(100-saving)/100
        n = price.bracket(lambda m: price.costs(m, ends)[1] > limit,
                          1_254_878, price.BASE.jobs)-1
        print("Budget, primaries, grants, upper years", saving, n, price.grants(n),
              round(float(price.costs(n, ends)[1]), 6))
        for q in (D(".85"), D(".86"), D(".877"), strong):
            model = schedule(n, f, q, h)
            print("Design, high, delivered at pair 1 and .5, pair limit", round(q, 8),
                  model.high, round(model.value(q, 1)-debit, 15),
                  round(model.value(q, D(".5"))-debit, 15),
                  round(model.pair_limit(required, q), 10))
            if (saving, q) in ((1, D(".877")), (5, strong)):
                print("Full, spread, slope, bonus, rounding and shortage",
                      *(round(v, 15) for v in (model.full, model.spread, model.slope,
                                               model.bonus, model.loss)))
                print("Largest allowed L", round(model.allowed_loss(required), 15))
                for w in map(D, ("1", "1.05", "1.10", "1.25")):
                    adjusted = q/(q+w*(1-q))
                    allowed = model.pair_limit(required, adjusted)
                    print("Reporting factor, retention floor, true pair limit",
                          w, round(adjusted, 10), round(allowed, 10))
                if saving == 1:
                    assert model.value(q, 1) > required
                    check_laws(n, q, D(1), h)
                else:
                    assert model.value(q, D(".5")) > required > model.value(q, 1)
                    check_laws(n, q, D(".5"), h)
                    boundary = model.pair_limit(required, q)
                    assert model.value(q, boundary-D("1e-12")) > required
                    assert model.value(q, boundary+D("1e-12")) < required
    # Test prices on either side of a crossing, without assuming a monotone
    # delivery probability when the integer retry count changes.
    for q, pair, center in ((D(".85"), D(1), price.BASE.jobs),
                             (D(".86"), D(1), price.BASE.jobs),
                             (D(".877"), D(1), 1_564_700),
                             (strong, D(".5"), 1_500_163)):
        left = center-20_000
        right = center
        def meets(n):
            return schedule(n, f, q, h).value(q, pair) >= required
        crossing = price.bracket(meets, left, right)
        years = price.costs(crossing, ends)[1]
        print("Witness q, pair, primaries, high, grants, years, saving %",
              round(q, 8), pair, crossing, schedule(crossing, f, q, h).high,
              price.grants(crossing), round(float(years), 6),
              round(float(100*(1-years/price.REFERENCE)), 6))
        print("Delivery just below and at",
              *(round(schedule(n, f, q, h).value(q, pair)-debit, 15)
                for n in (crossing-1, crossing)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep all exposure and probability assertions enabled")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--blocks", type=Path, help="48-row earlier support replay")
    args = parser.parse_args()
    price.ctx.prec = 192
    with localcontext() as arithmetic:
        arithmetic.prec = 65
        evaluate()
        if args.blocks:
            pair_data(args.blocks)
