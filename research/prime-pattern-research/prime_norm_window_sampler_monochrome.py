"""Conditional service prices and finite-grid checks on synthetic color lists."""

from collections import Counter
from itertools import combinations, product
from math import comb

from flint import arb, ctx

from prime_norm_prefix import LOSS
from prime_norm_window_sampler import prime_density
from prime_norm_window_sampler_admission import DEPTH, admission_tail
from prime_norm_window_sampler_bulk import LEVEL_BITS, START_BITS, WHEEL_BITS
from prime_norm_window_sampler_cubic import supply
from prime_norm_window_sampler_log import DEBIT
from prime_norm_window_sampler_occupancy import BLOCKS, SLOTS, V_MAX, V_MIN, WIDTH
from prime_norm_window_sampler_order import certificate
from prime_norm_window_sampler_spacing import calendar
from prime_norm_window_sampler_stages import ball
from prime_norm_window_sampler_votes import FIRST_COST, TAPE

SCALE = 1 << 24
MIDDLE = 46_800
CAP = 62_000_000_000
VISITS = 62_100_000_000
SHORT = 1 << 27


def miniature():
    """Two-bit words, all four edges of a two-by-two grid and all carry ties."""
    pairs = list(product(range(2), repeat=2))
    grid = range(4)
    offsets = []
    for u, v, x, y in product(grid, repeat=4):
        offsets.append([(a+b) % 4 for a, b in product((u, v), (x, y))])
    for i, j in combinations(range(len(pairs)), 2):
        histogram = Counter((row[i], row[j]) for row in offsets)
        assert len(histogram) == 16 and set(histogram.values()) == {16}
    ties = 0
    for a, b, u, v in product(grid, repeat=4):
        p, q = (u-a) % 4, (v-b) % 4
        carries = (p+q >= 4)-(u+v >= 4)
        exact = ((u+v) % 4-a-b)//4
        assert exact == carries-(u < a)-(v < b)
        ties += (p+q == 4)+(u+v == 4)
    # Ordinal zero is the constant. Every single-color item appears paired
    # with the opposite constant, even if the two nonconstant items clip.
    for a, b in product(range(1, 5), repeat=2):
        admitted = [(i, j) for i in range(a) for j in range(b) if i+j <= 3]
        assert (a == b == 1) == (admitted == [(0, 0)])
    print('offset tables, carry checks, ties, flag controls', 6, 256, ties, 16)


def concealed_slots():
    """Same separate signed marginals, different alignment and admission."""
    constant = (0, 1)
    red = [(constant, (SCALE//8, -1)), (constant,)]
    blue = [(constant, (SCALE//4, -1)), (constant,)]

    def total(left, right):
        return sum(s*t*(SCALE-a-b) for x, y in zip(left, right, strict=True)
                   for a, s in x for b, t in y)

    aligned = total(red, blue)
    separate = total(red, blue[::-1])
    assert aligned == SCALE and separate == 3*SCALE//8
    assert (aligned+SCALE//2)//SCALE == 1 and (separate+SCALE//2)//SCALE == 0
    # For fixed-weight red sets, a single blue query distinguishes membership.
    size = (WIDTH+1)//2
    baseline = WIDTH*SCALE-size*(7*SCALE//8)-3*SCALE//4
    assert baseline % SCALE == SCALE//4
    assert (baseline+5*SCALE//8+SCALE//2)//SCALE == (baseline+SCALE//2)//SCALE+1
    bits = (comb(WIDTH, size)-1).bit_length()
    print('aligned and separate integer scores, red message bits', aligned, separate, bits)


def demand(logz):
    two = arb(2)
    u = MIDDLE*two.log()
    red = arb(V_MAX)*arb.const_euler().exp()*(u+1/(2*u))
    blue = (logz+1/(2*logz))/(u-1/(2*u))
    assert red < 2340 and blue < 2340
    endpoint = two**(2*LEVEL_BITS-START_BITS)
    assert SLOTS*20*endpoint < 1 and WIDTH < 2**WHEEL_BITS
    mean = SLOTS*(red+blue+2*endpoint)
    variance = SLOTS*(red**3+blue**3+2*red*blue+1)
    assert mean < 46_010_000_000 < CAP < 2**36
    bulk = variance/(variance+(CAP-mean)**2)
    short = SLOTS*(red*blue+1)/SHORT**2
    collision = arb(2*CAP)/(VISITS-CAP)**2
    assert bulk < arb('.000985') and short < arb('.00299')
    print('red, blue, expected records, variance cap', *map(float, (red, blue, mean, variance)))
    print('bulk, shorter list, bucket visit debits', *map(float, (bulk, short, collision)))
    return bulk+short+collision


def cutoff(logz):
    two = arb(2)
    denom = logz+arb.const_euler()
    value = two**88*logz/denom
    threshold = ((SCALE-1) << 64)+16_093_112_180_956_765_264
    assert threshold-2 < value < threshold-1
    assert 4*denom/two**88 < 1
    extra = SLOTS*(8*denom/two**88+two**-LEVEL_BITS+2*two**(LEVEL_BITS-START_BITS))
    assert extra < two**-35
    print('cutoff, clip debit', threshold, float(extra))
    return extra


def score_moment(logz):
    two = arb(2)
    wheel = two**-WHEEL_BITS
    high = arb('.041')
    ratio = 1+251/logz
    projection = (1-(-wheel).exp()/ratio).sqrt()
    shift = two**-40
    assert two**-LEVEL_BITS/logz < shift
    logarithm = high*(ratio*arb('.04101')**2+(530000*two.log()+1)/logz).sqrt()
    norm = (1+wheel)*(1+two**-122)*(1+(projection+shift+logarithm)**2)
    bias = two**-87*(2*(1+logz)**3).sqrt()
    mean_square = ((norm/(arb(V_MIN)*logz)).sqrt()+bias)**2
    variance = high*(logz+251)/(4*SCALE**2)
    print('projection, logarithm, RMS bias, rounding variance',
          *map(float, (projection, logarithm, bias, variance)))
    return mean_square+variance


def gross(win, false, polynomial):
    divisor, coefficients = polynomial
    assert 0 < win < win+false < 1
    basis = [(i, d-i) for d in range(5) for i in range(d+1)]
    return sum(c*comb(BLOCKS, i)*comb(BLOCKS-i, j)*win**i*false**j
               for c, (i, j) in zip(coefficients, basis, strict=True))/divisor


def plans():
    two = arb(2)
    logz = LEVEL_BITS*two.log()
    assert supply() < ball(TAPE)
    assert WIDTH == 2**DEPTH-1 and BLOCKS == 300
    rho = prime_density(arb(V_MAX))
    polynomial = certificate(4)[1:]
    debit = ball(LOSS+DEBIT+TAPE)
    mark = (1+two**-122)/(arb(V_MIN)*logz)
    prime = WIDTH*rho*(1-(WIDTH-1)*(1+two**-WHEEL_BITS)*mark)
    flagged = WIDTH*mark
    success = gross(prime, flagged-prime, polynomial)
    print('direct mark, row win, row nonempty, gross, net',
          *map(float, (mark, prime, flagged, success, success-debit)))
    assert success-debit > arb('.53')
    workload = demand(logz)+cutoff(logz)
    moment = score_moment(logz)
    error = arb(1)/32
    contrast = 2*(WIDTH+1)-2-DEPTH
    loss = moment*((WIDTH-1)/(arb('.5')-error)**2+contrast/(1-error)**2)
    win = WIDTH*rho*(1-loss)
    false = WIDTH*(moment-rho)/(1-2*error)**2
    possible = WIDTH*moment/(arb('.5')-error)**2
    bound = gross(win, false, polynomial)
    tail = admission_tail(possible, 32, 10, 17)
    net = bound-debit-tail-workload
    print('rank moment, win, false, possible, gross, admissions tail, net',
          *map(float, (moment, win, false, possible, bound, tail, net)))
    assert arb('.5') < net < success-debit
    budget = calendar(BLOCKS, 3)-FIRST_COST
    base = 8*START_BITS+2304
    print('tape bytes for direct and ranks', base//8, (base+BLOCKS*(512+2*DEPTH)+7)//8)
    print('post-TF32 seconds, per row, per slot',
          *map(float, (budget, budget/BLOCKS, budget/SLOTS)))
    print('cap rates per second for records, boundary visits, logical payload bytes',
          *map(float, (CAP/budget, 2*VISITS/budget, 12*CAP/budget)))


if __name__ == '__main__':
    miniature()
    concealed_slots()
    with ctx.workprec(192):
        plans()
