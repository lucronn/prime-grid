"""Bound the two arrival times when screening can overlap the first proof."""

from fractions import Fraction
from itertools import product
from math import isqrt

from flint import arb, ctx

from prime_norm_prefix import H, LOSS
from prime_norm_window_sampler_laddercost import bands, calendar, constants, envelope, errors
from prime_norm_window_sampler_log import DEBIT
from prime_norm_window_sampler_moretime import COUNT, WIDTH, prices
from prime_norm_window_sampler_occupancy import V_MIN
from prime_norm_window_sampler_rails import shift_bound
from prime_norm_window_sampler_stages import ball


def finer_bands(level):
    u = 32
    while u < level:
        rise = max(1+isqrt(10*u-1), (u+127)//128)
        v = min(u+rise, level)
        assert u < v <= 2*u
        yield u, v
        u = v


def moments(level, slope, schedule, table, a, empty, cost):
    """Upper moments before adding the fixed per-segment cost."""
    c, mean_empty, square_empty, other, other_square = cost
    assert mean_empty < other and square_empty < other_square
    w = WIDTH
    tiny = arb(2)**-150
    powers = [arb(0) for _ in range(5)]
    total = arb(0)
    for u, v in schedule(level):
        price = arb(".01")+arb(slope)*(v-u)/10**6
        upper = envelope(u, table)[0]
        for j in range(1, 5):
            powers[j] += upper*((total+price)**j-total**j)
        total += price
    assert abs(total-c) < arb(2)**-120
    _, m1, m2, m3, m4 = powers
    low = envelope(level, table)[1]
    prime_high = 1/(arb(V_MIN)*(H-34)*arb(2).log())+tiny
    discarded = w*prime_high-a
    assert discarded > 0
    first = (w*(m1-low*c+tiny*c)+discarded*(c+other))/empty
    second = (w*m2+w**2*m1**2+tiny*(w*c)**2)/empty
    third = (w*m3+3*w**2*m1*m2+w**3*m1**3+tiny*(w*c)**3)/empty
    fourth = (w*m4+w**2*(4*m1*m3+3*m2**2)
              +6*w**3*m1**2*m2+w**4*m1**4+tiny*(w*c)**4)/empty
    return first, second, third, fourth


def wait_rate(mom, empty, base, horizon):
    first, second, third, fourth = mom

    def test(s):
        x = s*horizon
        residual = x.exp()-1-x-x*x/2-x**3/6
        raw = 1+s*first+s*s*second/2+s**3*third/6+residual*fourth/horizon**4
        return empty*(base*s).exp()*raw

    lo, hi = arb(0), -empty.log()/(first+base)
    for _ in range(48):
        mid = (lo+hi)/2
        if test(mid) < 1:
            lo = mid
        else:
            hi = mid
    assert lo > 0 and test(lo) < 1
    return lo


def residual_mgf(u, v, h, s):
    """Integrate the min(1,u/t,v/t²) survival envelope after clipping at h."""
    assert u*u < v and h > v/u
    first = u*(2+(v/(u*u)).log())
    second = 2*v-u*u+2*v*(h*u/v).log()
    x = s*h
    return 1+s*first+(x.exp()-1-x)*second/h**2


def price(level, slope, parallel_quarters, schedule, table, lam):
    rates, cost, stats, wrap = prices(level, slope, table, schedule)
    a, b, no_mark = rates
    c, _, _, u, v = cost
    empty = 1-a-b
    theta = a/(a+b)
    assert 0 < empty < no_mark < 1
    base = arb(".031")*WIDTH+arb("1.25")
    t1, t2 = calendar(1, 0, 1), calendar(2, 0, 1)
    final = t2+(t1-t2)*parallel_quarters/4
    m = moments(level, slope, schedule, table, a, empty, cost)
    s = wait_rate(m, empty, base, t1)
    solo, early, pair = t1-c-base, t2-c-base, final-2*(c+base)
    assert 0 < early < solo and 0 < pair < solo

    def delay(h):
        return (-s*h).exp()*residual_mgf(u, v, h, s)

    one = theta*(1-delay(solo))
    two = theta*(1-theta)*(1-delay(early)
                           -s*early*(-s*pair).exp()*residual_mgf(u, v, pair, s)**2)
    end = empty**COUNT
    shortage = theta*end+theta*(1-theta)*(end+COUNT*(1-empty)*empty**(COUNT-1))
    clocks = 2*(1+int(t1.floor().unique_fmpz()))
    movement = (COUNT-1)*(clocks*lam/4+4*arb(2)**-128)
    wrapping = COUNT*WIDTH*wrap
    net = one+two-shortage-movement-wrapping-ball(LOSS+DEBIT)
    print("level, slope, quarters, stages, wait rate", level, slope, parallel_quarters,
          stats[1][1], float(s))
    print("one, two, shortage, movement, wraps, net",
          *map(float, (one, two, shortage, movement, wrapping, net)))
    # Speculation can continue even when the first proof will succeed.
    reach = 2/(1-no_mark)+COUNT*(COUNT-1)*lam/4
    volumes = [WIDTH*(reach*mean+COUNT*lam*maximum/4) for mean, maximum in stats]
    print("expected positions, later seconds, visits, added bits",
          *map(float, (WIDTH*reach, *volumes)))
    assert net > arb(".5")


def check_paths():
    """Exercise all clock orderings and the two symbol replacements."""
    fixed = (1, 2, 1, 2, 3, 1)
    changes = orders = 0
    for overlap in range(5):
        def win(word, direct):
            elapsed = 0
            first = None
            for symbol, cost in zip(word, fixed):
                elapsed += cost
                if not symbol:
                    continue
                if first is None:
                    if symbol == 1:
                        return elapsed+4+3 <= 12
                    first = elapsed
                else:
                    if direct:
                        return symbol == 1 and max(first+4, elapsed+4-overlap)+4+3 <= 12
                    return symbol == 1 and first <= 1 and elapsed <= 1+overlap
            return False

        for row in product(range(3), repeat=len(fixed)):
            success = win(row, False)
            assert success == win(row, True)
            orders += 1
            for j, symbol in enumerate(row):
                if symbol != 2:
                    lower = row[:j]+((0 if symbol else 2),)+row[j+1:]
                    assert win(lower, False) <= success
                    changes += 1
    print("clock checks and replacements", orders, changes)


def check_wait():
    """Exact first crossing under independent, nonidentical positive costs."""
    rate = arb(".125")
    empty = Fraction(3, 5)
    checks = 0
    for length in range(1, 10):
        def failure(time, index):
            if time < 0:
                return Fraction(1)
            choices = (1, 3) if index % 2 else (1, 4)
            return empty*sum(failure(time-x, index+1) for x in choices)/2

        assert arb(3)/5*(rate.exp()+(4*rate).exp())/2 < 1
        actual = failure(length, 0)
        assert arb(actual.numerator)/actual.denominator < (-rate*length).exp()
        checks += 1
    print("exact crossing tests", checks)


if __name__ == "__main__":
    with ctx.workprec(192):
        constants()
        check_paths()
        check_wait()
        table = errors()
        lam = shift_bound()
        for params in ((70_000_000, 2000, 4, bands), (70_000_000, 2050, 4, finer_bands),
                       (71_000_000, 2060, 4, finer_bands), (70_000_000, 1800, 2, finer_bands),
                       (70_000_000, 1500, 1, finer_bands), (57_600_000, 800, 4, finer_bands),
                       (60_000_000, 1200, 4, finer_bands)):
            price(*params, table, lam)
