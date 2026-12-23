"""Invert complete 33/32-step timing prices on the protected five-factor grid."""

from contextlib import redirect_stdout
from dataclasses import dataclass
from decimal import Decimal as D, ROUND_CEILING, localcontext

import gfn_discovery_direct_budget as budget
from gfn_discovery_dot import price, protected_campaigns


YEAR_MS = D(price.YEAR)*1000


@dataclass(frozen=True)
class Campaign:
    density: D
    jobs: int
    starts: int
    score: D
    cap: D
    other: D
    mixed: int
    plain: int
    repeat: D
    forced: D

    @property
    def available_ms(self):
        return (self.cap-self.other)*YEAR_MS

    @property
    def limit(self):
        return self.available_ms/(self.mixed+self.plain+self.repeat)

    def years(self, m, p):
        """Price ms per step, including one normal exit per timed slice."""
        if not (0 < m < D("Infinity") and 0 < p < D("Infinity")):
            raise ValueError("require finite positive phase rates")
        total_ms = self.mixed*m+self.plain*p+self.repeat*max(m, p)
        return self.other+total_ms/YEAR_MS

    def mixed_cap(self, p):
        residual = self.available_ms-self.plain*p
        return min((residual-self.repeat*p)/self.mixed, residual/(self.mixed+self.repeat))

    def plain_cap(self, m):
        residual = self.available_ms-self.mixed*m
        return min((residual-self.repeat*m)/self.plain, residual/(self.plain+self.repeat))


def campaigns(delta_ms=D(2)):
    """Return both density cases with an excess charge per additional exit."""
    if not __debug__:
        raise RuntimeError("enable price and supply checks")
    if not 0 <= delta_ms < D("Infinity"):
        raise ValueError("require finite nonnegative excess charge")
    with localcontext() as context, redirect_stdout(None):
        context.prec = 60
        draws, exports = budget.geometry()
        mixed, primary, retry, fixed = budget.fees()
        assert (draws, exports, mixed, price.PLAIN) == (210444, 210762, 313882283, 18874367)
        windows = int((D(2)**(price.DEPTH-44)).to_integral_value(rounding=ROUND_CEILING))
        bits = 44+D(windows).ln()/D(2).ln()
        screen = price.EARLY*price.YEAR+(windows-(1 << 26))*price.FEE
        fourth = price.fourth_ceiling(price.LIVE)
        cases = []
        for density, jobs, target, cap in budget.ARMS:
            probability = price.PROBABILITY*density*bits
            score, starts, _ = price.supply_score(jobs, probability, fourth)
            previous = price.supply_score(jobs-1, probability, fourth)[0]
            assert previous < target <= score-D("6e-37")
            extra = budget.PREMIUM*starts
            forced = 13959*jobs+683*extra
            overhead = screen+fixed+3*86400+jobs*primary+starts*retry
            # Plan setup, checked import, excess above existing draw/export fees.
            external_ms = 1000*(jobs+extra)+D("160.2131")*(318*jobs+extra)
            external_ms += 5*((draws+exports)*jobs+1367*extra)
            other = (1000*overhead+external_ms+forced*delta_ms)/YEAR_MS
            cases.append(Campaign(density, jobs, starts, score, cap, other, mixed*jobs,
                                  price.PLAIN*jobs, budget.SPAN*extra, forced))
        return tuple(cases)


def replay_static():
    """Check the new whole-slice calculation against the prior internal-credit model."""
    first, second = protected_campaigns()
    gain_ms = (first[6]-141*D(".660279"))/1000
    end_ms = D(".5")+(25*price.PLANES+8*price.LANES)*price.STEP/price.WORK/1000
    lost_ms = 1+end_ms+gain_ms
    _, m, p = price.V_RATES
    old_m, old_p = m+(end_ms-32*gain_ms)/33, p+(end_ms-31*gain_ms)/32
    assert old_m < old_p
    print("Static synthetic mixed, plain, incremental exit ms",
          *(round(t, 12) for t in (old_m, old_p, lost_ms)))
    for case, old in zip(campaigns(lost_ms), (first, second), strict=True):
        assert (case.density, case.jobs, case.starts, case.score, case.cap) == old[:5]
        assert old[6] == first[6]
        result = case.years(old_m, old_p)
        assert abs(result-old[5]) < D("1e-40")
        print("Static control years", round(result, 9))


def check(case):
    t = case.limit
    assert abs(case.mixed_cap(t)-t) < D("1e-45")
    assert abs(case.plain_cap(t)-t) < D("1e-45")
    for offset in (D("-.1"), D(0), D(".1")):
        fixed = t+offset
        for m, p in ((case.mixed_cap(fixed), fixed), (fixed, case.plain_cap(fixed))):
            assert abs(case.years(m, p)-case.cap) < D("1e-40")
            assert case.years(m-D(".000001"), p) < case.cap < case.years(m+D(".000001"), p)
            assert case.years(m, p-D(".000001")) < case.cap < case.years(m, p+D(".000001"))

    print("Density, jobs, starts, score, other years, extra exit years/ms", case.density,
          case.jobs, case.starts, round(case.score, 13), round(case.other, 9),
          round(case.forced/YEAR_MS, 9))
    _, m, p = price.V_RATES
    factor = case.available_ms/(case.mixed*m+(case.plain+case.repeat)*p)
    assert abs(case.years(factor*m, factor*p)-case.cap) < D("1e-40")
    print("Equal ms, mixed limit at V plain, plain limit at V mixed, uniform V cut %",
          *(round(v, 12) for v in (t, case.mixed_cap(p), case.plain_cap(m), 100*(1-factor))))
    for direction in (-1, 1):
        m, p = t+direction*D(".05"), t-direction*D(".1")
        pooled = (33*m+32*p)/65
        actual, wrong = case.years(m, p), case.years(pooled, pooled)
        assert direction*(actual-case.cap) > 0 > direction*(wrong-case.cap)
        print("33:32 control, correct and pooled margin years",
              round(case.cap-actual, 6), round(case.cap-wrong, 6))
    p = t-D(".2")
    m = case.mixed_cap(p)+D(".0003")
    actual = case.years(m, p)
    wrong = case.other+(case.mixed*m+(case.plain+case.repeat)*p)/YEAR_MS
    assert m > p and actual > case.cap > wrong
    print("Retry control, correct and plain-only margin years",
          round(case.cap-actual, 6), round(case.cap-wrong, 6))


if __name__ == "__main__":
    with localcontext() as context:
        context.prec = 60
        replay_static()
        for case in campaigns():
            check(case)
        for ms in (0, 2, 5):
            print("Incremental exit ms, equal-rate limits", ms,
                  *(round(case.limit, 12) for case in campaigns(ms)))
