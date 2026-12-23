"""Check the signed-lift allowance at the unrounded 32-way recovery ceilings."""

from decimal import Decimal as D, localcontext

from flint import arb, ctx

import gfn_pair_envelope as signed
import gfn_prefix_recovery as recovery
from gfn_ring_interval_cost import _plans
from gfn_wave_final import checkpoints


ONE = arb(1)
SLOTS = recovery.PAIRED.pairs
STARTS = recovery.ATTEMPTS
RESERVED = (STARTS-1)*SLOTS


def robbins(trials, limit, p):
    """Same simultaneous upper bound as retry_tail, without its numerical floor."""
    k = limit-RESERVED+1
    x = arb(k)/trials
    assert p < x < 1
    cost = k*(x/p).log()+(trials-k)*((1-x)/(1-p)).log()
    coefficient = (arb(trials)/(arb("6.283185307179586")*k*(trials-k))).sqrt()
    ratio = (k+1)*(1-p)/(k+1-(trials+1)*p)
    result = coefficient*(ONE/(12*trials)-cost).exp()*ratio
    assert 0 < result < 1
    return result


def bernstein(originals, limit, p):
    trials = originals+limit
    excess = limit-RESERVED+1-trials*p
    assert excess > 0
    return (-excess**2/(2*(trials*p*(1-p)+excess/3))).exp()


def first(q, earlier):
    return recovery.INTERVALS*q*sum(earlier**i for i in range(STARTS))


def compare(plan, p0, q0, alarm, q):
    """Leave the old overload tail intact. Charge both sub-pool tails in full."""
    (limit, slow), rows = checkpoints(plan.jobs)
    assert 0 < q < p0 and 0 < alarm and limit == plan.retries
    p = p0+alarm
    headroom = first(q0, p0)-first(q, p-q)
    assert headroom > 0
    margins = []
    for rank, _, _ in rows:
        originals = recovery.INTERVALS*rank
        trials = originals+limit
        old = robbins(trials, limit, p0)
        new = robbins(trials, limit, p)
        archived = recovery.pressure(rank, recovery.PAIRED, (limit, slow), D(1))
        assert archived[1] == 1
        assert abs(old-arb(str(archived[2]))) < arb("2e-55")
        assert 81*rank <= recovery.slow_limit(rank)
        extra = originals*(p**STARTS-p0**STARTS)+new-old
        extra += bernstein(rank, recovery.TERMINAL, p)
        extra += bernstein(81*rank, slow, p)
        margins.append(headroom-extra)
    assert len(margins) == 13 and all(gap > arb("2e-13") for gap in margins)
    assert all(gap > margins[0] for gap in margins[1:])
    print("Density, checkpoints, minimum margin", plan.density, len(rows), margins[0].str(16))


def study():
    assert SLOTS == 41 and RESERVED == 287 and STARTS == 8
    signed.envelope()
    high = arb(str(recovery.pool.ONE))
    low = arb(str(recovery.pool.TWO))
    p0 = 1-(-high).exp()
    q0 = high**3/6
    one = p0-(-high).exp()*(high+high**2/2)
    two = 1-(-low).exp()*(1+low)
    assert 0 < two < one < q0
    eps = arb(signed.SPAN_RISK.numerator)/signed.SPAN_RISK.denominator
    assert one+eps < arb("4e-8") < q0
    plans = _plans()[1]
    # Both Poisson laws are covered by the larger hardware tails.
    for alarm, overload in ((eps, arb("4e-8")), (q0-one, q0)):
        print("Alarm ceiling and common overload cap", alarm.str(16), overload.str(16))
        for plan in plans:
            compare(plan, p0, q0, alarm, overload)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable comparison checks")
    with ctx.workprec(256), localcontext() as context:
        context.prec = 60
        study()
