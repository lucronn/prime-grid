"""Price two proof attempts after generating a wheel of unit-step rows."""

from itertools import product
from math import comb

from flint import arb, ctx

from prime_norm_prefix import H, LOSS
from prime_norm_window_sampler_bulk import LEVEL_BITS, START_BITS
from prime_norm_window_sampler_flatstart import LEVEL, bands
from prime_norm_window_sampler_laddercost import calendar, constants, envelope, errors, first_wrap
from prime_norm_window_sampler_log import DEBIT
from prime_norm_window_sampler_occupancy import V_MIN, V_MAX
from prime_norm_window_sampler_overlap import residual_mgf, wait_rate
from prime_norm_window_sampler_rails import LEVEL as PAIR_LEVEL, pair_limits
from prime_norm_window_sampler_stages import ball

ROWS = 6144
WIDTH = 4096
TWO = arb(2)
QUARTER = LEVEL_BITS//4
PLANS = (
    # Complete upfront cutoff, upfront seconds, later microseconds per added bit.
    (32, 30_000, 2_050),
    (34, 75_000, 2_050),
    (35, 115_000, 2_050),
    (36, 260_000, 1_950),
    (38, 950_000, 1_500),
    (39, 1_650_000, 1_200),
)


def movement():
    q = 2**60
    count = 2*q/arb(2*q).log()-arb("1.25506")*q/arb(q).log()
    contraction = (START_BITS//60)/count+arb.pi()/2**48
    assert contraction < arb("2e-10")
    attempts = 80*ROWS
    expected = attempts*count/(q//2)
    exhausted = (-((expected-ROWS)**2)/(2*expected)).exp()
    bits = START_BITS+attempts*60+(ROWS-1)*(192+48)
    ambiguous = ROWS*(1+2*ROWS)*TWO**-64
    tape = exhausted+ambiguous+(ROWS-1)*TWO**-131
    assert bits <= 120_000_000*8 and exhausted < TWO**-1000
    assert calendar(1, 0, 1) < TWO**24
    debit = (ROWS-1)*2*25*contraction+tape
    print("walk norm, input bytes, guard, movement",
          float(contraction), bits//8, float(ambiguous), float(debit))
    return debit


def bounds():
    assert PAIR_LEVEL == LEVEL == 70_000_000
    assert WIDTH < 2**20 and 2*ROWS < 2**16
    assert 3+110_730_949+2**21+START_BITS+16 < H-30
    endpoint = (1+2*LEVEL_BITS*TWO.log())*TWO**(2*LEVEL_BITS-START_BITS)
    assert (1+endpoint)/(arb(V_MIN)*TWO.log()) < 36
    assert 2*QUARTER < LEVEL and 3*QUARTER > LEVEL
    assert 4*QUARTER == LEVEL_BITS
    assert 2*LEVEL_BITS < H-34


def charges(start, slope, table):
    """Power increments are nonnegative because each position stops once."""
    full = wraps = visits = arb(0)
    marginal = [arb(0)]*5
    multiple = [arb(0)]*4
    for x, y in bands(start):
        price = arb(".01")+arb(slope)*(y-x)/10**6
        upper = envelope(x, table)[0]+TWO**-150
        harmonic = arb(36)/min(x, QUARTER)
        visits += upper
        for j in range(1, 5):
            increment = (full+price)**j-full**j
            marginal[j] += upper*increment
            if j < 4:
                multiple[j] += harmonic*increment
        full += price
        wraps += first_wrap(x, y, 16)
    return full, marginal, multiple, wraps, visits


def conditional_costs(w, mark_high, a, b, false_low, costs):
    full, marginal, multiple, _, _ = costs
    _, m1, m2, m3, m4 = marginal
    _, x, y, z = multiple
    empty = 1-a-b
    first = (w*m1-(a+false_low)*full)/empty
    second = (w*m2+w**2*x**2)/empty
    third = (w*m3+3*w**2*x*y+w**3*x**3)/empty
    fourth = (w*m4+w**2*(4*x*z+3*y**2)+6*w**3*x*x*y+w**4*x**4)/empty
    # A prime can be required to pass a higher cutoff than a false mark.
    # The leading position gets three quarters for a pair, half for a triple.
    pair = 36*w**2/min(3*QUARTER*a, LEVEL*false_low)
    triple = 36*w**3/(2*QUARTER*min(a, false_low))
    u, v = pair*x, pair*y+triple*x*x
    assert u > w*m1/(1-w*mark_high)
    assert v > (w*m2+w**2*x*x)/(1-w*mark_high)
    assert 0 < a+false_low <= w*mark_high and first > 0
    return (first, second, third, fourth), u, v


def counts(start, upfront):
    """Rosser and Schoenfeld, Theorem 1. Charge even the wheel primes."""
    log_x = start*TWO.log()
    count = TWO**start/log_x*(1+3/(2*log_x))
    # Projection only. Full row-pass samples enter here in microseconds per prime.
    projected = count*arb("70.24")/10**6
    print("prime count upper, time at sampled rate, allowed us/prime",
          float(count), float(projected), float(upfront*10**6/count))
    assert projected < upfront


def schedule(start, upfront, slope, table, debit):
    w = WIDTH
    tiny = TWO**-150
    p = 1/(arb(V_MAX)*H*TWO.log())-tiny
    p_high = 1/(arb(V_MIN)*(H-34)*TWO.log())+tiny
    high, low = envelope(LEVEL, table)
    high += tiny
    low -= tiny
    pm, mm = pair_limits(False, p_high, high)
    a = w*p-comb(w, 2)*pm
    b = w*(high-p)
    false_low = w*(low-p_high)-comb(w, 2)*mm
    empty = 1-a-b
    no_mark = 1-w*low+comb(w, 2)*mm
    assert 0 < false_low < b and 0 < a and 0 < empty < no_mark < 1
    costs = charges(start, slope, table)
    full, marginal, _, wrap, visits = costs
    moments, u, v = conditional_costs(w, high, a, b, false_low, costs)

    base = arb(".001")*w+arb("1.25")
    t1 = calendar(1, 0, 1)-upfront
    t2 = calendar(2, 0, 1)-upfront
    rate = wait_rate(moments, empty, base, t1)
    solo, early, pair = t1-full-base, t2-full-base, t1-2*(full+base)
    assert 0 < early < pair < solo

    def delay(h):
        return (-rate*h).exp()*residual_mgf(u, v, h, rate)

    theta = a/(a+b)
    one = theta*(1-delay(solo))
    two = theta*(1-theta)*(1-delay(early)-rate*early*delay(pair)*residual_mgf(u, v, pair, rate))
    shortage = theta*empty**ROWS+theta*(1-theta)*(
        empty**ROWS+ROWS*(1-empty)*empty**(ROWS-1))
    risk = debit+ROWS*w*wrap+ball(LOSS+DEBIT)
    net = one+two-shortage-risk
    print("entry, upfront, us, first, second, exhaustion, other loss, net",
          start, upfront, slope, *map(float, (one, two, shortage, risk, net)))
    counts(start, upfront)
    assert net > arb(".5")
    if start == 35:
        print("per-site charge and visits, empty mean, mark residual moments, wait rate",
              *map(float, (marginal[1], visits, moments[0], u, v, rate)))
        next_band = next(bands(start))[1]
        seconds = arb(".01")+arb(slope)*(next_band-start)/10**6
        minimum = TWO**next_band/(next_band*TWO.log())-arb("1.25506")*TWO**start/(start*TWO.log())
        print("next exponent, cost, minimum visits, required global visits/s",
              next_band, float(seconds), float(minimum), float(minimum/(seconds*w*ROWS)))
        assert minimum*arb("70.24")/10**6 > 1000*365*86400


def controls():
    # The dyadic comparison has exactly one accepting rectangle or none.
    checks = 0
    for bits in range(1, 9):
        for t, upper in product(range(1<<bits), repeat=2):
            rectangles = int(t == upper)
            for shift in range(bits):
                rectangles += (t >> shift) % 2 == 0 and (t >> shift)+1 == (upper >> shift)
            assert rectangles == (t <= upper)
            checks += 1
    print("dyadic comparison checks", checks)
    # For up to four disjoint roots per prime, the complete independent
    # weight of each nonempty support lies below the simultaneous sieve weight.
    cases = 0
    for prime in (5, 7, 11, 13, 17, 29, 37):
        for roots in range(1, 5):
            assert (prime**roots-(prime-1)**roots)*(prime-roots) <= roots*(prime-1)**roots
            cases += 1
    print("local harmonic comparisons", cases)


if __name__ == "__main__":
    with ctx.workprec(192):
        constants()
        bounds()
        controls()
        penalty = movement()
        rates = errors()
        for plan in PLANS:
            schedule(*plan, rates, penalty)
