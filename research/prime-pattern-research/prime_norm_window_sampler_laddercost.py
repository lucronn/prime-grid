"""Two-proof and one-proof horizons for stopped short cubic segments."""

from fractions import Fraction
from itertools import product
from math import comb, factorial, isqrt, prod

from flint import arb, ctx

from prime_norm_prefix import H, LOSS
from prime_norm_window_sampler import D_EXP, PRIMARY, REPLAY, SQUARE
from prime_norm_window_sampler_log import DEBIT
from prime_norm_window_sampler_mix import LIMIT, MESH, SCALE
from prime_norm_window_sampler_occupancy import V_MIN, V_MAX
from prime_norm_window_sampler_scalar import first_wrap
from prime_norm_window_sampler_stages import ball
from prime_norm_window_sampler_thin import SLOWDOWN, errors, shifts

PLANS = (
    # Prefix width, segments, level, extension width, segments, level, microseconds per bit.
    (16_384, 768, 70_000_000, 16_384, 0, 70_000_000, 250),
    (16_384, 624, 70_000_000, 32_768, 256, 60_000_000, 790),
    (16_384, 624, 70_000_000, 32_768, 320, 70_000_000, 800),
    (16_384, 640, 68_000_000, 32_768, 256, 60_000_000, 770),
    (16_384, 740, 62_000_000, 32_768, 240, 62_000_000, 650),
    (16_384, 840, 60_000_000, 32_768, 180, 60_000_000, 550),
    (20_480, 840, 58_000_000, 32_768, 180, 58_000_000, 350),
    (24_576, 912, 57_400_000, 32_768, 108, 57_400_000, 250),
)


def constants():
    two = arb(2)
    assert 79*(LIMIT//80)+48-219_000_000 < -180
    assert LIMIT+90+48-219_000_000 < -180
    assert H//2+30+48-219_000_000 < -180
    logz = LIMIT*two.log()
    lower = (-arb.const_euler()).exp()/(arb(V_MAX)*(logz+1))
    assert -lower.log() < 17
    assert arb(17)**79/factorial(79) < lower/SCALE


def bands(level):
    """Always charge TF32 separately, then keep each subsequent rise at most a doubling."""
    u = 32
    while u < level:
        step = max(isqrt(32*u-1)+1, (u+31)//32)
        v = min(level, u+step)
        assert u < v <= 2*u
        yield u, v
        u = v


def envelope(h, table):
    two = arb(2)
    if h*80 <= LIMIT:
        # The anchor Bonferroni calculation only needs D=80h, even at h=32.
        high = low = 1
    else:
        j = LIMIT*MESH//h-MESH
        high = int(table[0][j])
        low = int(table[1][j])
    a = h*two.log()
    normal = (-arb.const_euler()).exp()
    hi = (1+arb(high)/SCALE)*normal/(arb(V_MIN)*(a-1/(2*a)))
    lo = (1-arb(low)/SCALE)*normal/(arb(V_MAX)*(a+1/(2*a)))
    assert 0 < lo < hi < 1
    return hi, lo


def transfer(width, level, table):
    """Pessimistic outcomes by leading symbol and ordered pair."""
    two = arb(2)
    p = 1/(arb(V_MAX)*H*two.log())
    upper_p = 1/(arb(V_MIN)*(H-34)*two.log())
    m, low = envelope(level, table)
    f = m-p
    lower_f = low-upper_p
    assert 0 < p < upper_p < low < m and lower_f > 0
    epsilon = two**-170
    n2, n3 = comb(width, 2), comb(width, 3)
    first_prime = width*p-n2*m*upper_p
    first_false = width*f-n2*low*lower_f+n3*m*m*f
    fp = n2*lower_f*p-2*n3*m*f*upper_p
    ff = n2*f*f
    margin = epsilon*width**3
    a, b, c, d = first_prime-margin, first_false+margin, fp-margin, ff+margin
    empty = 1-a-b
    assert a > 0 and b > c+d and c > 0 and d > 0 and empty > 0
    # Upper bounds on no marks and exactly one false in an independent segment.
    no_marks = 1-width*low+n2*m**2+margin
    assert 0 < no_marks < 1
    return a, b, c, d, empty, no_marks


def credit(prefix, backup, n, extra):
    a, b, c, d, e, _ = prefix
    total = (1-e**n)/(1-e)
    first = a*total
    second = c*total+(b-c-d)*a/(1-e)*(total-n*e**(n-1))
    u, _, _, _, v, _ = backup
    last = e**n*u*(1-v**extra)/(1-v)
    return first, second, last


def check_credit(prefix, backup, n, extra, value):
    """Replay the closed form by applying the two continuation operators directly."""
    a, b, c, d, e, _ = prefix
    u, _, _, _, v, _ = backup
    one = two = arb(0)
    for _ in range(extra):
        two = u+v*two
    for _ in range(n):
        two += (1-two)*a-(two-one)*b+(1-one)*c-one*d
        one = a+e*one
    assert abs(two-value) < arb(2)**-120


def calendar(n, slots, count):
    index = H-110_730_948-2
    linear = n*(4*index+D_EXP-3)+4*H-2
    available = 290*86400-10_800-120-Fraction(31*slots, 1000)-Fraction(count-1, 4)
    available -= (n*PRIMARY+REPLAY)*SQUARE*SLOWDOWN+Fraction(linear, 1000)
    return ball(available)


def workload(level, width, count, table, slope, lam):
    """First four cost moments per position, then a fourth moment for a stationary walk."""
    two = arb(2)
    mean_low = visits = increments = wraps = spent = arb(0)
    moments = [arb(0)]*5
    length = 0
    for u, v in bands(level):
        length += 1
        high, low = envelope(u, table)
        cost = arb(1)/100+arb(slope)*(v-u)/10**6
        visits += high
        increments += high*(v-u)
        mean_low += low*cost
        for j in range(1, 5):
            moments[j] += high*((spent+cost)**j-spent**j)
        spent += cost
        wraps += first_wrap(u, v, 16)
    _, m, a, b, c = moments
    # Covers every additive endpoint in joint costs through order four.
    tiny = two**-160
    cap = width*spent
    w2 = width*(width-1)
    w3, w4 = w2*(width-2), w2*(width-2)*(width-3)
    var = width*a+w2*(m**2-mean_low**2)+tiny*cap**2
    fourth = width*c+w2*(4*m*b+3*a**2)+6*w3*m*m*a+w4*m**4+tiny*cap**4
    total = fourth_bound(count, var, fourth, cap, lam)
    return (width*(m+tiny*spent), total.sqrt().sqrt(), var.sqrt(), width*count*wraps,
            width*(visits+tiny*length), width*(increments+tiny*level), length)


def fourth_bound(count, var, fourth, cap, lam):
    edge = cap*(var*fourth).sqrt()
    gap = lam/(1-lam)
    # Partitions of four ordered times, with multiplicities.
    total = count*fourth+3*count*(count-1)*var**2
    total += count*gap*(8*edge+6*fourth)
    total += 12*count**2*gap*edge
    total += 12*(count+count**2)*gap**2*cap**2*var
    return total


def live(prefix, backup, n, extra, rate):
    """Expected segment counts on the ideal walk when stopping after two marks."""
    _, b, _, _, _, e = prefix
    f = backup[-1]
    start = (1-e**n)/(1-e)+b*(1-n*e**(n-1)+(n-1)*e**n)/(1-e)**2
    tail = e**n*(1-f**extra)/(1-f)
    return (start+n*(n-1)*rate/4, tail+extra*(n+extra)*rate/2)


def price(w1, n, h1, w2, extra, h2, slope, table, shift):
    assert n+extra < 1024 and max(w1, w2) <= 2**16
    lam, bad, _ = shift
    prefix, backup = transfer(w1, h1, table), transfer(w2, h2, table)
    first, second, last = credit(prefix, backup, n, extra)
    check_credit(prefix, backup, n, extra, first+second+last)
    execution = ball(LOSS+DEBIT)
    debit = execution+(n+extra-1)*(lam/2+bad)
    s1, s2 = w1*n, w2*extra
    two = calendar(2, s1, n)
    one = calendar(1, s1+s2, n+extra)
    a, bound1, sd1, wrap1, visits1, inc1, bands1 = workload(h1, w1, n, table, slope, lam)
    b, bound2, sd2, wrap2, visits2, inc2, bands2 = workload(h2, w2, extra, table, slope, lam)
    room2 = two-n*a
    room1 = one-n*a-extra*b
    loss2 = (bound1/room2)**4 if room2 > 0 else arb(1)
    loss1 = ((bound1+bound2)/room1)**4 if room1 > 0 else arb(1)
    net = first+second+last-debit-loss1-loss2-wrap1-wrap2
    l1, l2 = live(prefix, backup, n, extra, lam)
    visits = visits1*l1+visits2*l2+lam/4*(s1*bands1+s2*bands2)
    increments = inc1*l1+inc2*l2+lam/4*(s1*h1+s2*h2)
    expected = a*l1+b*l2+lam/2*(n*sd1+extra*sd2)
    print('schedule, bands', w1, n, h1, w2, extra, h2, slope, bands1, bands2)
    print('caps, means, fourth roots', *map(float, (two, one, n*a, n*a+extra*b, bound1, bound1+bound2)))
    print('first, second, no-mark extension, debit, wraps, overrun2, overrun1, net',
          *map(float, (first, second, last, debit, wrap1+wrap2, loss2, loss1, net)))
    print('expected slots, visits, increments, expected seconds',
          *map(float, (w1*l1+w2*l2, visits, increments, expected)))
    assert net > arb('.5')
    return net


def controls():
    # Enumerate all placement patterns, including several hits at a segment boundary.
    total = 0
    for row in product(range(3), repeat=8):
        active = [v for v in row if v]
        a = b = c = d = 0
        for i, v in enumerate(active):
            if v == 1:
                a += 1-i
                c += active[:i].count(2)*(2-i)
            else:
                b += 1-i+comb(i, 2)
                d += active[:i].count(2)
        assert a <= int(active[:1] == [1]) and b >= int(active[:1] == [2])
        assert c <= int(active[:2] == [2, 1]) and d >= int(active[:2] == [2, 2])
        total += 1

    # Direct two-segment prefix and one-segment extension under probabilities
    # (empty, prime, false) = (2,1,2)/5, with two positions in each segment.
    segment = [Fraction(n, 25) for n in (7, 14, 2, 4, 4, 4)]
    truth = [0, 0, 0]
    for row in product(range(3), repeat=6):
        head = [v for v in row[:4] if v]
        rest = [v for v in row[4:] if v]
        weight = prod((2, 1, 2)[v] for v in row)
        if head[:1] == [1]:
            truth[0] += weight
        if head[:2] == [2, 1]:
            truth[1] += weight
        if not head and rest[:1] == [1]:
            truth[2] += weight
    assert credit(segment, segment, 2, 1) == tuple(Fraction(v, 5**6) for v in truth)

    # A lazy walk on three sites with centered contraction 1/4.
    checks = 0
    values = (-3, -1, 4)
    for size in range(1, 8):
        fourth = 0
        for path in product(range(3), repeat=size):
            weight = prod(1+(a == b) for a, b in zip(path, path[1:]))
            centered = sum(values[(v+i) % 3] for i, v in enumerate(path))
            fourth += weight*centered**4
            checks += 1
        bound = fourth_bound(size, arb(26)/3, arb(338)/3, 4, arb(1)/4)
        assert fourth <= bound*3*4**(size-1)
    print('pointwise word checks, complete weighted paths, walk paths', total, 3**6, checks)


if __name__ == '__main__':
    with ctx.workprec(192):
        controls()
        constants()
        table, shift = errors(), shifts()
        for schedule in PLANS:
            price(*schedule, table, shift)
