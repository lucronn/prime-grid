"""Capacity and adaptive-query bounds for nested primitive parity groups."""
from fractions import Fraction as F
from math import comb, isqrt, log, prod

from quadratic_line_radius_strip_singular_grid_cmspinbudget import HEIGHT, projection

K = (HEIGHT-3)//2
MEAN = F(15229, 10**12)
SECOND = F(26988, 10**20)
SLOPE = F(435, 1000)
CURVATURE = F(21, 100)
FLOOR = F(12, 100)
MAX_SINGLE = F(215, 1000)
BASE = max(F(r-33, comb(r, 17)) for r in range(34, 220))
SCALE = F(39, 43)**16*F(288, 1024)


def counts(lag):
    edge = isqrt(32 << (2*lag))
    stride = pow(2, K-lag-1, 5)
    return sum((edge-r)//5-(-edge-1-r)//5 for r in range(5) if stride*r % 5 in (0, 1, 4))


SIZES = [counts(lag) for lag in range(23)]
PAIR = [SECOND*n*n/2 for n in SIZES]
SINGLE = [MEAN*n-2*double for n, double in zip(SIZES, PAIR)]


def check_bins():
    # All possible consecutive interval lengths and all selection phases.
    least = 512
    for size in (362, 363):
        for phase in range(5):
            kept = {i for i in range(size) if (phase+i*pow(2, K-6, 5)) % 5 in (0, 1, 4)}
            pairs = [(i, i+256) for i in kept if i+256 in kept]
            assert len({x for pair in pairs for x in pair}) == 2*len(pairs)
            least = min(least, len(pairs))
            assert len(pairs) >= 14 and len(kept) >= 29
    assert SIZES[0] >= 2 and all(b-a >= 2 for a, b in zip(SIZES, SIZES[1:6]))
    print("Core counts, minimum disjoint sibling pairs", SIZES[:6], least)


def charge(r):
    return BASE*F(comb(r, 17), r) if r >= 17 else F(0)


def check_moments():
    assert MEAN > .95*3.6999/(HEIGHT*log(2))
    assert SECOND < 1.05*(3.7003/((HEIGHT-25)*log(2)))**2
    assert SECOND < 1.05*(3.7003/(99999999*log(10)))**2
    assert all(b > a for a, b in zip(SINGLE, SINGLE[1:]))
    assert all(b > a for a, b in zip(PAIR, PAIR[1:]))
    assert SINGLE[-1] < MAX_SINGLE and SINGLE[-1]+PAIR[-1] < 1
    assert BASE == F(2, comb(35, 17))
    assert all(charge(r) >= F(max(0, r-33), r) for r in range(1, 220))
    assert max(SINGLE)*F(1, 2) < SINGLE[-2]
    assert PAIR[-1]/2 > PAIR[-2]
    for lag, nano in ((20, 2151178), (21, 4302362), (22, 8604727)):
        limit = F(nano, 10**9)*SCALE
        for r in (27, 28, 29):
            assert MEAN*SIZES[lag]*charge(r) <= limit
        print("Lag, 28-survivor charge, TF43 maximum-width debit",
              lag, float(MEAN*SIZES[lag]*charge(28)), float(limit))


def schedule(questions, retained):
    """Independent root recursion with a cost-free terminal capacity allowance."""
    value = F(0)
    lags = ()
    for budget in range(1, questions+1):
        options = [(value, lags)]
        for lag, p in enumerate(SINGLE):
            for root in (0, 1):
                q = budget-root-max(lag-5, 0)
                if q < 0:
                    continue
                f = min(F(1), F(1 << q, retained)) if lag >= 5 else F(1)
                continuation = (1-p)*value if root else F(0)
                options.append((f*p+continuation, (lag,)+(lags if root else ())))
        value, lags = max(options)
    return float(value)-.002, lags[:5]


def envelope(x):
    x = min(x, F(1))
    return SLOPE*x-CURVATURE*x*x


def model(retained):
    total = retained << 17
    rows = []
    max_pair = F(0)
    for lag in range(6, 23):
        bins = 1 << (lag-6)
        share = F(bins*retained, total)
        density = (SINGLE[lag]-SINGLE[lag-1])/share
        max_pair = max(max_pair, (PAIR[lag]-PAIR[lag-1])/(bins*(retained//2)))
        assert density < SLOPE
        rows.append((max(FLOOR, density), share))
    assert MAX_SINGLE*SLOPE/(1-MAX_SINGLE) < FLOOR
    assert 2*CURVATURE < SLOPE and SLOPE**2 < 2*CURVATURE
    x = mass = F(0)
    for density, share in sorted(rows, reverse=True):
        x += share
        mass += density*share
        assert mass <= envelope(x)
    assert x == 1-F(1, 1 << 17)
    return total, (MEAN*SIZES[5]+max_pair)/(1-MAX_SINGLE)


def adaptive_bound(q, retained, extra=0):
    total, hidden = model(retained)
    capacities = [1]+[1 << i for i in range(q+extra)]
    assert sum(capacities) == (1 << (q+extra))
    no_hit = prod(1-envelope(F(c, total)) for c in capacities)
    return float(1-no_hit), float(1-no_hit+(q+extra+1)*hidden)


if __name__ == "__main__":
    check_bins()
    check_moments()
    control, _, days = projection(40, 672, F(22, 21))
    assert .50100608 <= control < .50100609
    print("TF40 control, days at 24 and 23", control, days, [d*24/23 for d in days])
    for r in (20, 21, 28, 29, 33):
        print("23-question sequential sensitivity", r, schedule(23, r))
    for r in (27, 28, 29):
        print("Survivors, adaptive bounds at 22, 23, 24 questions",
              r, [adaptive_bound(q, r) for q in (22, 23, 24)])
    assert adaptive_bound(23, 28)[1] < .50 < adaptive_bound(23, 28, 1)[1]
