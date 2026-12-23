"""Conditional selection on translated copies of one early mask."""

from fractions import Fraction
from math import comb, factorial, prod

from flint import arb, ctx

from prime_norm_prefix import H, LOSS
from prime_norm_window_sampler import D_EXP, PRIMARY, REPLAY, SQUARE
from prime_norm_window_sampler_cubic import pi
from prime_norm_window_sampler_log import DEBIT
from prime_norm_window_sampler_mix import MESH, ROUNDS, SCALE, bounds
from prime_norm_window_sampler_occupancy import EARLY
from prime_norm_window_sampler_rails import shift_bound
from prime_norm_window_sampler_smooth import integrals
from prime_norm_window_sampler_stages import ball
from prime_norm_window_sampler_thin import SLOWDOWN

BITS = {22: 215_000_000, 23: 209_000_000}
GROUPS = 3
MODULUS = 32
CAP = 8


def constants(table):
    two = arb(2)
    log_two = two.log()
    # Check the smooth terminal estimates at the reduced budget.
    a = (min(BITS.values())-1000)*log_two/2**ROUNDS/80
    delta = 1/(2*a*a-1)
    assert a > 440 and delta < arb("3e-6")
    loss = (1/a+4/a**2)*8/3+10*(4*a+1)/a**2+2*(4*a+1)*(-a).exp()
    assert loss+(-2*a).exp() < arb(".1")
    for order, cap in ((2, "1.105"), (4, "1.002")):
        terms = integrals(arb(order))
        main = order+sum((-1)**j*i for j, (i, _) in enumerate(terms, 1))
        assert arb.const_euler().exp()/((1-delta)*(main-arb(".1")/a)) < arb(cap)
    assert two**(200*(1+EARLY)-min(BITS.values()))+arb(22)**200/factorial(200) < two**-352
    counts = {h: pi(1 << h) for h in range(2, 25)}
    cumulative = 0
    for h in range(3, 25):
        cumulative += h*(counts[h]-counts[h-1])
        if h in BITS:
            assert 3+110_730_949+cumulative+BITS[h]+26 < H-30
            assert H//2+30-BITS[h] < -180
    # A necessary length condition for this proof using the full 24-bit wheel.
    lower = cumulative-(counts[24]-counts[2])
    max_bits = H-3-110_730_948-lower
    assert max_bits < 198_000_000
    h = 70_000_000
    j = 198_000_000*MESH//h-MESH
    ratio = h*arb.const_euler().exp()/H/(1+arb(int(table[j]))/SCALE)
    maximum = 1-(1-ratio)**2
    assert maximum < arb(".499")
    print("minimum log, smooth loss, TF24 box bits, ideal ceiling",
          float(a), float(loss), max_bits, float(maximum))
    return counts


def price(bits, k, h, width, rows, strip, upper, norm):
    two = arb(2)
    ln2 = two.log()
    half = k//2-100
    visits = mean = second = spent = early = late = wraps = arb(0)
    a = bits
    while a < h:
        b = min(h, a+(a+3)//4)
        charge = arb(".01")+arb(".000250")*(b-a)
        if a == bits:
            probability = arb(1)
        elif a <= EARLY:
            probability = upper*(-arb.const_euler()).exp()/(a-1/(2*a*ln2**2))+two**-352
            early += charge*upper/a
        else:
            probability = upper*(1+two**-180)/a
            late += charge*upper/min(a, half//2)
        if 16*a < H:
            j = min(16, (k-256)//b)
            mass = ((b+1/(2*b*ln2**2))/(a-1/(2*a*ln2**2))).log()
            wraps += (mass**j/factorial(j)+two**(j*b-k))/comb(16, j)
        visits += probability
        mean += charge*probability
        second += charge*probability*(2*spent+charge)
        spent += charge
        a = b
    n = width*rows
    cov = (2*early*late+late**2)*(1+two**-170)+two**-150
    variance = n*(second+(width-1)*cov)*(1+norm)/(1-norm)
    linear = 2*(4*(H-110_730_948-2)+D_EXP-3)+4*H-2
    left = 290*86400-10_800-120-Fraction(31*(n+strip), 1000)-Fraction(rows-1, 4)
    left -= (2*PRIMARY+REPLAY)*SQUARE*SLOWDOWN+Fraction(linear, 1000)
    spare = ball(left)-mean*n
    assert spare > 0
    timeout = variance/(variance+spare**2)
    print("visits, mean, SD, seconds available, late, first-wrap",
          *map(float, (visits*n, mean*n, variance.sqrt(), left, timeout, wraps*n)))
    return timeout+wraps*n


def plan(bits, rows, width, h, table, counts, norm):
    k = BITS[bits]
    n = rows*width
    periods = counts[bits]-counts[20]
    strip = width+periods
    assert strip < 2**20 and rows % GROUPS == 0 and n <= 3*2**22
    two = arb(2)
    ln2 = two.log()
    gamma = arb.const_euler()
    error = 1/(2*bits*ln2**2)
    lower, upper = (gamma.exp()*(bits+sign*error) for sign in (-1, 1))
    half = k//2-100
    end = (1+2*half*ln2)*two**(2*half-k)
    assert end < two**-170 and h < half < 2*h
    pm = (1+end)*upper**2/(h*half-h**2//2)
    mm = (1+end)*upper**2/(h**2-(2*h-half)**2//2)
    j = (k-1000)*MESH//h-MESH
    coefficient = (1+arb(int(table[j]))/SCALE)*(-gamma).exp()/(h-1/(2*h*ln2**2))
    g = width*(lower/H-two**-180)
    u = width*(lower*coefficient+two**-800)
    u_max = width*(upper*coefficient+two**-800)
    assert 0 < g < u < u_max < 1
    failure = 1-g/u
    direct = 1-failure**2-(1-u)**rows*(1-failure**2)
    direct -= rows*u*(1-u)**(rows-1)*failure*(1-failure)
    reached = direct/g
    earlier = reached*comb(width, 2)*pm
    group = rows//GROUPS
    overflow = GROUPS*(1-sum(comb(group, i)*u_max**i*(1-u_max)**(group-i)
                             for i in range(CAP+1)))
    base, extra = divmod(MODULUS, CAP)
    forced = CAP*comb(base, 2)+extra*base
    overflow += rows*comb(width, 2)*mm/forced
    tape = k//8+279*(rows-1)
    print("wheel, rows, width, exponent, slots, strip, tape, repeated roots saved",
          bits, rows, width, h, n, strip, tape, (rows-1)*periods)
    late = price(bits, k, h, width, rows, strip, upper, norm)
    raw = direct-earlier-late-ball(LOSS+DEBIT)-(rows-1)*two**-128
    cached = raw-(rows-1)*norm/2
    modular = raw-overflow-(rows-1)*3*MODULUS*norm/4
    print("ideal, preemption, group overflow, cached, modular",
          *map(float, (direct, earlier, overflow, cached, modular)))
    assert cached > modular > arb(".5")


def controls():
    # A synthetic mask has one excluded residue per additional period.
    periods = (13, 17, 19, 23)
    stride = prod(periods)
    width = 6
    length = width+len(periods)
    checked = errors = 0
    for seed in range(256):
        def mask(translation):
            return tuple(all((i+seed+translation) % q for q in periods)
                         for i in range(length))
        initial = mask(0)
        assert sum(initial) >= width
        for row in range(1, 9):
            assert mask(stride*row) == initial
            errors += mask(stride*row+1) != initial
            checked += 1
    assert errors
    print("matching masks, one-off mismatches", checked, errors)


if __name__ == "__main__":
    controls()
    with ctx.workprec(192):
        table = bounds()
        counts = constants(table)
        norm = shift_bound()
        for args in ((22, 768, 16384, 70_000_000), (22, 1350, 8192, 70_000_000),
                     (22, 2592, 4096, 70_000_000), (23, 3072, 4096, 70_000_000),
                     (23, 3072, 4096, 66_000_000)):
            plan(*args, table, counts, norm)
