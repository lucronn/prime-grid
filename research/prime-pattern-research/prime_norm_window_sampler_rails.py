"""Two first-occupied affine rows from a single moving intercept."""

from fractions import Fraction
from itertools import product
from math import comb

import numpy as np
from flint import arb, ctx

from prime_norm_prefix import H, LOSS
from prime_norm_window_sampler import D_EXP, PRIMARY, REPLAY, SQUARE
from prime_norm_window_sampler_bulk import LEVEL_BITS, START_BITS
from prime_norm_window_sampler_log import DEBIT
from prime_norm_window_sampler_meter import first_wrap, moments, steps
from prime_norm_window_sampler_mix import LIMIT, MESH, SCALE, bounds
from prime_norm_window_sampler_occupancy import EARLY, V_MAX, V_MIN
from prime_norm_window_sampler_stages import FIXED, ball
from prime_norm_window_sampler_thin import SLOWDOWN

LEVEL = 70_000_000
GROUPS = 3
DENOM_BITS = 1024
NUMERATOR_BITS = 1152
JITTER_BITS = 56


def shift_bound():
    two = arb(2)
    sigma = arb(91)/100
    cutoff = 27
    a = cutoff*two.log()
    total = 1+(arb.const_euler().exp()*(a+1/(2*a))).log()
    exponent = two**(cutoff*(1-sigma))*total/sigma
    exponent += START_BITS/(cutoff*(two**(cutoff*sigma)-1))
    resonance = (exponent+(1+DENOM_BITS*(sigma-1))*two.log()).exp()
    centered = resonance+arb.pi()/2**JITTER_BITS
    assert resonance < arb("2e-16") and centered < arb("2.5e-16")
    print("resonance, norm", float(resonance), float(centered))
    return centered


def rates():
    two = arb(2)
    low = 1/(arb(V_MAX)*H*two.log())-two**-180
    high = 1/(arb(V_MIN)*(H-34)*two.log())+two**-180
    j = LIMIT*MESH//LEVEL
    relative = arb(int(bounds()[j-MESH]))/SCALE
    a = LEVEL*two.log()
    mark = (1+relative)*(-arb.const_euler()).exp()/(arb(V_MIN)*(a-1/(2*a)))
    mark += two**-800
    assert low > two**-24 and LIMIT+90+24+24-START_BITS < -800
    print("prime low, prime high, mark high", *map(float, (low, high, mark)))
    return low, high, mark


def pair_limits(shared, high, mark):
    if shared:
        return high*mark, mark**2
    two = arb(2)
    mass = (arb(V_MIN)*two.log())**2
    end = (1+2*LEVEL_BITS*two.log())*two**(2*LEVEL_BITS-START_BITS)
    assert end < two**-170 and LEVEL < LEVEL_BITS < 2*LEVEL
    prime_area = LEVEL*LEVEL_BITS-Fraction(LEVEL**2, 2)
    mark_area = LEVEL**2-Fraction((2*LEVEL-LEVEL_BITS)**2, 2)
    return (1+end)/(mass*ball(prime_area)), (1+end)/(mass*ball(mark_area))


def cost(rows, width, shared, norm):
    n = rows*width
    bands = list(steps(LEVEL, 4))
    visits, mean, second, covariance = moments(bands, arb(".000250"))
    if not shared:
        # The deterministic first indicator has exactly zero covariance.
        early = late = arb(0)
        for a, b in bands:
            charge = ball(FIXED)+arb(".000250")*(b-a)
            if 20 < a <= EARLY:
                early += charge*36/a
            if a > EARLY:
                late += charge*36/min(a, LEVEL_BITS//2)
        covariance = 2*early*late+late**2+arb(2)**-150
    variance = n*(1+norm)/(1-norm)*(second+(width-1)*covariance)
    wraps = n*sum(first_wrap(a, b, 16) for a, b in bands)
    seconds = 290*86400-10_800-120-Fraction(31*n, 1000)-Fraction(rows-1, 4)
    linear = 2*(4*(H-110_730_948-2)+D_EXP-3)+4*H-2
    seconds -= (2*PRIMARY+REPLAY)*SQUARE*SLOWDOWN+Fraction(linear, 1000)
    margin = ball(seconds)-mean*n
    assert margin > 0
    late_risk = variance/(variance+margin**2)
    print("visits, time left, mean, SD, delay risk, band wrap",
          *map(float, (visits*n, seconds, mean*n, variance.sqrt(), late_risk, wraps)))
    return late_risk+wraps


def plan(rows, width, shared, modulus, cap, density, norm):
    n = rows*width
    assert 0 < n <= 2**24 and width < 2**20 and rows % GROUPS == 0
    assert 3+110_730_949+2**21+START_BITS+26 < H-30
    low, high, mark = density
    pm, mm = pair_limits(shared, high, mark)
    g, u = width*low, width*mark
    assert 0 < g < u < 1
    f = u-g
    reached = sum((1-u)**j+j*f*(1-u)**(j-1) for j in range(rows))
    ideal = g*reached
    miss = f/u
    direct = 1-miss**2-(1-u)**rows*(1-miss**2)-rows*u*(1-u)**(rows-1)*(miss-miss**2)
    assert direct.overlaps(ideal)
    debit = reached*comb(width, 2)*pm
    group = rows//GROUPS
    overflow = GROUPS*(1-sum(comb(group, i)*u**i*(1-u)**(group-i)
                             for i in range(cap+1)))
    base, extra = divmod(modulus, cap)
    forced = cap*comb(base, 2)+extra*base
    overflow += rows*comb(width, 2)*mm/forced

    def movement(states):
        return (rows-1)*(states*norm/4+arb(2)**(DENOM_BITS-NUMERATOR_BITS))

    tape = (1+int(shared))*START_BITS+(rows-1)*(DENOM_BITS+NUMERATOR_BITS+JITTER_BITS)
    calls = GROUPS-1+2*(1+(n//GROUPS-1).bit_length())
    print("shared slope, rows, width, modulus, cap, positions, calls, tape bytes",
          shared, rows, width, modulus, cap, n, calls, tape//8)
    time = cost(rows, width, shared, norm)
    raw = ideal-debit-time-ball(LOSS+DEBIT)
    cached = raw-movement(2)
    net = raw-overflow-movement(3*modulus)
    assert cached > net > arb(".5")
    print("prime/mark, mark/mark, ideal, earlier debit, group debit, cached, modular",
          *map(float, (pm, mm, ideal, debit, overflow, cached, net)))


def obstruction(density):
    """An exchangeable ternary law matching the two homogeneous site moments."""
    p, _, q = density
    n = 12_582_912
    mean = n*p
    second = n*(n-1)*p**2
    two, three = mean-second/2, (second-mean)/3
    assert two > 0 and three > 0 and two+three < 1
    t = (q-p)/(1-p)
    upper = 0
    for a, chance in ((2, two), (3, three)):
        loss = sum(comb(n-a, f)*t**f*(1-t)**(n-a-f)*comb(f, 2)/comb(a+f, 2)
                   for f in range(2, 40))
        upper += chance*(1-loss)
    assert upper < arb(".458621")
    print("zero, two, three, success ceiling", *map(float, (1-two-three, two, three, upper)))


def lookup(word, width, group_size, modulus):
    result = []
    for base in range(0, len(word), group_size):
        x = base
        while x < base+group_size and sum(word[x:base+group_size]) % modulus:
            end = base+group_size
            while end-x > 1:
                middle = (x+end)//2
                if sum(word[x:middle]) % modulus:
                    end = middle
                else:
                    x = middle
            result.append(x)
            if len(result) == 2:
                return result
            x = (x//width+1)*width
    return result


def controls():
    safe = errors = skipped = 0
    for word in product((0, 1), repeat=12):
        expected = [j+word[j:j+3].index(1) for j in range(0, 12, 3) if any(word[j:j+3])][:2]
        answer = lookup(word, 3, 6, 4)
        if max(sum(word[:6]), sum(word[6:])) < 4:
            assert answer == expected
            safe += 1
            skipped += expected != [i for i, v in enumerate(word) if v][:2]
        else:
            errors += answer != expected
    assert safe and errors and skipped
    print("safe, wrapped errors, row skips", safe, errors, skipped)
    # Exact three-outcome recursion. The lower bound charges only rows reached.
    win, fail = 2, 3
    sequences = failures = 0
    for law in product(((0, 3), (1, 0), (1, 3), (2, 3), (4, 3)), repeat=5):
        one = two = 0
        for k, (g, f) in enumerate(reversed(law)):
            one, two = 8**k*g+(8-g-f)*one, 8**k*g+f*one+(8-g-f)*two
        lower = 0
        for i, (g, _) in enumerate(law):
            reach = 3**i+(i*fail*3**(i-1) if i else 0)
            lower += reach*min(win, g)*8**(4-i)
        assert lower <= two
        failures += two < sum((j+1)*3**j*win*8**(4-j) for j in range(5))
        sequences += 1
    print("replacement laws, errors dropping the debit", sequences, failures)
    # Composite denominators are allowed. Verify all nonconstant Fourier modes.
    modes = 0
    for size in (32, 64, 128):
        for q in range(8, 16):
            weights = np.zeros(size)
            for u, v in product(range(q), range(4)):
                weights[(size*u//q+v) % size] += 1/(4*q)
            for k, value in enumerate(np.fft.fft(weights)[1:size//2+1], 1):
                assert abs(value) <= int(k % q == 0)+np.pi/4+1e-12
                modes += 1
    print("walk Fourier checks", modes)


if __name__ == "__main__":
    with ctx.workprec(192):
        density, norm = rates(), shift_bound()
        obstruction(density)
        for args in ((768, 16_384, False, 16, 7), (96, 131_072, True, 32, 8),
                     (192, 65_536, True, 16, 7), (174, 65_536, True, 32, 8)):
            plan(*args, density, norm)
    controls()
