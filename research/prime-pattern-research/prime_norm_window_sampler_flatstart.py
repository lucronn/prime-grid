"""Initial segment fees and gaps under the two-arrival cubic draw model."""

from functools import cache
from itertools import product
from math import comb, isqrt

from flint import arb, ctx

from prime_norm_prefix import H, LOSS
from prime_norm_window_sampler_laddercost import (
    calendar, constants, envelope, errors, first_wrap, transfer,
)
from prime_norm_window_sampler_log import DEBIT
from prime_norm_window_sampler_mix import LIMIT
from prime_norm_window_sampler_moretime import COUNT, WIDTH
from prime_norm_window_sampler_occupancy import V_MIN, V_MAX
from prime_norm_window_sampler_overlap import residual_mgf, wait_rate
from prime_norm_window_sampler_rails import shift_bound
from prime_norm_window_sampler_stages import ball


LEVEL = 70_000_000


def bands(start):
    if start < 32:
        yield start, 32
        start = 32
    while start < LEVEL:
        step = max(1+isqrt(10*start-1), (start+127)//128)
        end = min(start+step, LEVEL)
        yield start, end
        start = end


def inflation(start, resume):
    """Upper and lower reciprocal density ratios for a missing interval."""
    if start == resume:
        return arb(1), arb(1)
    assert 20 <= start < resume <= 128 < LIMIT//(4096*80)
    a, b = start*arb(2).log(), resume*arb(2).log()
    high = (b+1/(2*b))/(a-1/(2*a))
    low = (b-1/(2*b))/(a+1/(2*a))
    assert 1 < low < high
    return high, low


def stopped(start, resume, slope, terminal, rate, wrap):
    ratio, _ = inflation(start, resume)
    cost = risk = arb(0)
    powers = [arb(0)]*4

    def add(price, upper):
        nonlocal cost
        assert 0 < upper <= 1
        for j in range(1, 5):
            powers[j-1] += upper*((cost+price)**j-cost**j)
        cost += price

    for u, v in bands(resume):
        upper = rate(start) if u == resume else ratio*rate(u)
        add(arb(".01")+arb(slope)*(v-u)/10**6, upper)
        risk += wrap(u, v, 16)
    if start < resume:
        add(arb(terminal), ratio*rate(LEVEL))
    return cost, powers, risk


def net(profile, fee, table, lam):
    """Apply the overlap clock with a variable flat fee and stopped cost profile."""
    w = WIDTH
    c, (m1, m2, m3, m4), wrap = profile
    m, low = envelope(LEVEL, table)
    a, b, _, _, e, _ = transfer(w, LEVEL, table)
    theta = a/(a+b)
    high = 1/(arb(V_MIN)*(H-34)*arb(2).log())
    p = 1/(arb(V_MAX)*H*arb(2).log())
    tiny = arb(2)**-150
    false = w*(low-high)-comb(w, 2)*m*(m-p)-w**3*arb(2)**-170
    assert 2*false > w*(m-p+tiny) and 2*a > w*(high+tiny)
    assert a > arb(".0001") and false > arb(".0001") and 1-w*(m+tiny) > arb(".5")
    u = 2*w*(m1+tiny*c)
    v = 2*(w*m2+w*(w-1)*m1**2+tiny*(w*c)**2)
    first = (w*(m1-low*c+tiny*c)+(w*(high+tiny)-a)*(c+u))/e
    second = (w*m2+w**2*m1**2+tiny*(w*c)**2)/e
    third = (w*m3+3*w**2*m1*m2+w**3*m1**3+tiny*(w*c)**3)/e
    fourth = (w*m4+w**2*(4*m1*m3+3*m2**2)
              +6*w**3*m1**2*m2+w**4*m1**4+tiny*(w*c)**4)/e
    base = arb(".001")*w+arb("1.25")+arb(fee)
    t1, t2 = calendar(1, 0, 1), calendar(2, 0, 1)
    s = wait_rate((first, second, third, fourth), e, base, t1)
    solo, early, pair = t1-c-base, t2-c-base, t1-2*(c+base)

    def delay(h):
        return (-s*h).exp()*residual_mgf(u, v, h, s)

    one = theta*(1-delay(solo))
    two = theta*(1-theta)*(1-delay(early)-s*early*delay(pair)*residual_mgf(u, v, pair, s))
    shortage = theta*e**COUNT+theta*(1-theta)*(e**COUNT+COUNT*(1-e)*e**(COUNT-1))
    clocks = 2*(1+int(t1.floor().unique_fmpz()))
    movement = (COUNT-1)*(clocks*lam/4+4*arb(2)**-128)
    return one+two-shortage-movement-COUNT*w*wrap-ball(LOSS+DEBIT)


def permanent(start, resume, table):
    """Gross credit in this comparison with infinite supply and zero delay."""
    upper, lower = inflation(start, resume)
    m, low = envelope(LEVEL, table)
    m *= upper
    low *= lower
    p = 1/(arb(V_MAX)*H*arb(2).log())
    high = 1/(arb(V_MIN)*(H-34)*arb(2).log())
    w = WIDTH
    margin = w**3*arb(2)**-170
    a = w*p-comb(w, 2)*m*high-margin
    b = w*(m-p)-comb(w, 2)*low*(low-high)+comb(w, 3)*m*m*(m-p)+margin
    assert 0 < a < b < 1-a and high < low < m
    return 1-(b/(a+b))**2


def controls():
    changes = 0
    for hits in product((0, 1), repeat=8):
        for i in range(7):
            for j in range(i+1, 8):
                early = hits[:i]+hits[j:]
                delayed = early+hits[i:j]
                assert any(delayed) == any(hits)
                changes += any(early) != any(hits)
                count = delayed.index(1)+1 if any(delayed) else len(delayed)
                for r in range(1, 5):
                    assert count**r == sum((k+1)**r-k**r for k in range(8)
                                           if not any(delayed[:k]))
    print("synthetic rows, omitted differences", 256*28, changes)


def check():
    constants()
    controls()
    table, lam = errors(), shift_bound()
    wrap = cache(first_wrap)

    @cache
    def rate(u):
        return arb(1) if u == 20 else envelope(u, table)[0]

    for start, fee, slope in ((32, "61.44", 2050), (20, 0, 2040), (20, 0, 2050),
                              (25, 25, 2050), (25, 2, 2080), (32, 65, 2050),
                              (40, 96, 2050), (50, 126, 2050), (64, 157, 2050),
                              (80, 183, 2050), (128, 237, 2050)):
        profile = stopped(start, start, slope, 0, rate, wrap)
        bound = net(profile, fee, table, lam)
        print("flat", start, fee, slope, float(bound))
        if fee == "61.44":
            assert arb(".50026843") < bound < arb(".50026844")
        if (start, slope) == (20, 2050):
            assert bound < arb(".5")
        else:
            assert bound > arb(".5")

    for start, resume, fee, slope in ((20, 32, 0, 1300), (25, 32, 2, 1630),
                                      (32, 40, "61.44", 1660), (32, 50, "61.44", 1340),
                                      (32, 64, "61.44", 1050), (32, 128, "61.44", 540)):
        gross = permanent(start, resume, table)
        reference, reduced = (net(stopped(start, resume, x, 1000, rate, wrap), fee, table, lam)
                              for x in (2050, slope))
        print("gap", start, resume, fee, slope, float(gross), float(reference), float(reduced))
        assert gross < arb(".5") and reference < arb(".5") < reduced


if __name__ == "__main__":
    with ctx.workprec(192):
        check()
