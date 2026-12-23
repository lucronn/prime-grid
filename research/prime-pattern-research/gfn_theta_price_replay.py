"""Cross-check the annual nomination gates and whole-list signed credit offers."""

from bisect import bisect_left
from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from math import ceil

from flint import arb, ctx

import gfn_wave_draw_audit as draw
from gfn_theta_occupancy import HEIGHT, LOSS, SIZE, STEP, TARGET, ball, costs, hazard, nominal
from structure import progression_primes


def annual_prices():
    # Sieve progression positions by all possible small divisors, including the
    # analytical extension, then accumulate upward at 35 decimal places.
    columns = progression_primes(STEP, 1 << 44)
    short, extra = 0, 0
    rank_mass = large = ordinary = 0
    scale = 10**35
    for q in columns:
        if q < 1 << 32:
            continue
        term = -(-scale // (q*(q//STEP)))
        ordinary += term
        if q < 1 << 43:
            short += 1
            rank_mass += short*term
        else:
            extra += 1
            large += term
    assert (short, extra) == (72672, 69498)
    start = 1 << 21
    wheel = arb(5760)*(15015+start)/(STEP*15015*start**2)
    risk = wheel + arb(large)/scale + arb(rank_mass)/(scale*(1 << 20))
    print("Tail, ranked tests and total marginal", (wheel+arb(large)/scale).str(15),
          (arb(rank_mass)/scale).str(15), risk.str(15))
    assert arb(ordinary)/scale+wheel < arb("1.919270195e-11")
    for density, field_rows, sparse_rows in (("1", 4100263, 4100227), (".99", 4141680, 4141643)):
        p = nominal(HEIGHT, 32)*arb(density)
        for degree, n in ((55532140, field_rows), (55532128, field_rows), (0, sparse_rows)):
            def score(rows):
                charge = arb(".282")*rows*(rows-1)*p**2/(2*(SIZE-1))+arb("1.47e-9")
                gross = 1-(1-p)**rows-charge
                if degree:
                    return gross*(1-arb(degree)*(rows-1)/(1 << 65))-arb(SIZE)/(1 << 64)
                hazards = [hazard(SIZE, rows, t) for t in range(1, 4)]
                assert max(hazards) == hazards[1] and min(hazards[1:]) > 0
                assert ball(hazards[1]) > arb(".2")
                return gross-ball(hazards[1])*SIZE*risk-arb(SIZE)/(1 << 64)

            assert score(n-1) < arb(str(TARGET)) < score(n) < score(n+1)
            allowances = [(31557600-fee-(0 if degree else 30))/n for fee in costs()]
            print("Density, degree, quota, net floor, s/row", density, degree, n,
                  (score(n)-arb(str(LOSS))).str(16), *(round(a, 10) for a in allowances))


def joined_prices():
    ranks = draw.ranks
    endpoints, widths = ranks.read_endpoints()
    n = endpoints[-1]
    assert n == 3129803
    tails = (2720687, 1758989, 970861, 387918, 129763, 29759)
    steps = sorted(set(endpoints).union(n-t for t in tails))
    gamma = ceil((1 << 23)*(ranks.PLAIN/ranks.MIXED-1))
    assert gamma == 51579 and len(steps) == 262
    credits = [widths[bisect_left(endpoints, i)]-gamma*sum(n-t < i for t in tails)
               for i in steps]
    assert credits == sorted(credits, reverse=True)
    assert sum((b-a)*c for a, b, c in zip([0]+steps[:-1], steps, credits, strict=True)) == 1259547300441
    with redirect_stdout(None):
        rates = ranks.mean_floors()
        fees = ranks.tariff(4, ranks.carry.prices())
    points, spread, _ = draw.grid(steps, [v+100000 for v in credits], rates)
    assert abs(spread-D("211180721117303949.43")) < D(".005")
    for density, first, target, expected_x, expected_price in (
            ("1", 1572256, ".500088250030704", 396650, "112909.5593107664"),
            ("1", 1572256, ".5000883399640719", 396600, "112909.5754532564"),
            (".99", 1588130, ".5000884319127850", 396625, "114032.9137858600"),
            (".99", 1588130, ".5000884516941769", 396600, "114032.9219385897")):
        offers = []
        for cap in range(first-1, first+17):
            raw, (starts, _) = draw.discovery(cap, D(density), n, rates[-1])
            if raw <= D(target):
                continue
            variance = draw.sampling(cap, n, rates[-1], spread)
            allowed = (raw-D(target))*cap
            best = max((x for x, p in points.items()
                        if draw.passes(allowed, p.centered_gap, p.variance+variance)), default=None)
            if best is None:
                continue
            point = points[best]
            jobs = min(draw.expected_jobs(point.centered_gap, point.variance+variance))
            score = raw-jobs/cap
            assert score >= D(target)
            x = best-100000
            price, blocks = draw.audit.price(cap, cap*x, starts, [], fees, 8)
            assert blocks == 3*cap
            offers.append((price, cap, x, score))
        price, cap, x, score = min(offers)
        assert x == expected_x and abs(price-D(expected_price)) < D("1e-9")
        print("Density, minimum price, cap, credit and score", density, round(price, 10),
              cap, x, round(score, 16))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable price checks")
    with localcontext() as context, ctx.workprec(192):
        context.prec = 54
        annual_prices()
        joined_prices()
