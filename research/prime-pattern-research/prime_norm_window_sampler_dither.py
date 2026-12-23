"""One geometric threshold for all rounded Möbius weights of a row."""

from functools import cache
from math import comb, factorial, gcd, isqrt
from random import Random
from time import process_time

import numpy as np
from flint import arb, ctx

from prime_norm_prefix import LOSS
from prime_norm_window_sampler import prime_density
from prime_norm_window_sampler_admission import DEPTH, admission_tail
from prime_norm_window_sampler_bulk import START_BITS, WHEEL_BITS
from prime_norm_window_sampler_cubic import supply
from prime_norm_window_sampler_fft import small_weights
from prime_norm_window_sampler_fold import signed_count
from prime_norm_window_sampler_log import DEBIT
from prime_norm_window_sampler_occupancy import BLOCKS, SLOTS, V_MAX, V_MIN, WIDTH
from prime_norm_window_sampler_order import certificate
from prime_norm_window_sampler_panels import progression
from prime_norm_window_sampler_spacing import calendar
from prime_norm_window_sampler_stages import ball
from prime_norm_window_sampler_votes import FIRST_COST, TAPE

LEVEL = 13*2**23
PREFIX = 63
SEED = 96
TERMS = 2048


def twist(stride, k):
    """Uniform absolute bound for a partial twisted rough Möbius sum."""
    ln2 = arb(2).log()
    low = WHEEL_BITS*ln2
    c = arb(V_MAX)*arb.const_euler().exp()*(1+1/(2*low**2))
    a = low+4*arb(k).log()
    t = 2*arb.pi()*k/(stride*ln2)
    integral = (a*a+4*a+8)*(-a/2).exp()/(4*arb.pi())
    bound = c*(a+arb('3.4')/t+2/(a*t*t)+(t+3+(2*t+3)/(a*t))*integral)
    return bound, c


def zero_mode(g):
    """RMS envelope for the untwisted term of the shifted floor."""
    # At large X, both the smooth count and the rough count are small.
    bits = 4096
    two = arb(2)
    sigma = arb(39)/40
    wheel = 2**WHEEL_BITS
    prime_mass = -arb(V_MIN).log()
    rough = arb(V_MAX)+prime_mass**41/factorial(41)+two**(40*WHEEL_BITS-bits)
    smooth_cost = (prime_mass+1)*arb(wheel)**(1-sigma)/sigma
    smooth_cost += arb(LEVEL)/(WHEEL_BITS*(arb(wheel)**sigma-1))
    smooth = smooth_cost.exp()*two**(-bits*(1-sigma))
    assert rough+smooth < arb('.041') and smooth_cost < 14
    # At smaller X use 1 and bound the last band of the Selberg norm.
    return (arb('.041')**2*g+(g-1)+arb(bits)/LEVEL).sqrt()


@cache
def energy(stride):
    two = arb(2)
    ln2 = two.log()
    length = LEVEL*ln2
    low = WHEEL_BITS*ln2
    assert LEVEL % stride == 0 and WIDTH < 2**WHEEL_BITS
    assert 1+2/(2*low**2-1) < arb('1.006')
    assert 2+arb('2.006')*ln2 < arb('3.4')
    assert low > 8 and WHEEL_BITS >= 20
    assert WIDTH*2**24*two**(2*LEVEL-START_BITS)*(1+2*length) < two**-122
    total = sum((twist(stride, k)[0]/k)**2 for k in range(1, TERMS+1))
    last, c = twist(stride, TERMS)
    assert last > 4*c
    remainder = (last**2+8*c*last+32*c**2)/TERMS
    spectral = (total+remainder)/(2*arb.pi()**2)
    g = (1+251/length)*(two**-WHEEL_BITS).exp()
    debit = (1+1/length)*(1-1/g).sqrt()+1/length
    zero = zero_mode(g)
    debit += (1+arb.const_euler())*arb(V_MAX)*zero
    noise = (arb(V_MAX)*stride*ln2)**2*((g*spectral).sqrt()+zero/arb(12).sqrt())**2
    moment = (1+two**-122)*(1+debit**2+noise)/(arb(V_MIN)*length)
    floor_error = two**-SEED+2/(stride*ln2*two**PREFIX)
    incidence = arb(V_MAX)*(length+251)+two**(LEVEL-START_BITS)
    coupling = SLOTS*incidence*floor_error
    print('stride, C(1), Fourier square sum, bias norm, noise, moment, grid coupling',
          stride, *map(float, (twist(stride, 1)[0], spectral, debit, noise, moment, coupling)))
    return moment, coupling


def price(stride, accuracy, cap, a, b):
    unit = LEVEL//stride
    moment, coupling = energy(stride)
    error = arb(1)/accuracy
    rho = prime_density(arb(V_MAX))
    path = (WIDTH-1)/(arb('.5')-error)**2+(2*WIDTH-DEPTH)/(1-error)**2
    win = WIDTH*rho*(1-moment*path)
    false = WIDTH*(moment-rho)/(1-2*error)**2
    possible = WIDTH*moment/(arb('.5')-error)**2
    assert 0 < win < win+false < possible < 1
    _, divisor, coeff = certificate(4)
    basis = [(i, d-i) for d in range(5) for i in range(d+1)]
    gross = sum(c*comb(BLOCKS, i)*comb(BLOCKS-i, j)*win**i*false**j
                for c, (i, j) in zip(coeff, basis, strict=True))/divisor
    overflow = admission_tail(possible, cap, a, b)
    net = gross-overflow-coupling-ball(LOSS+DEBIT+TAPE)
    calls = BLOCKS+cap*(DEPTH+2)
    # Reuse the root residue for its orientation. Each contrast is one
    # signed mask, or two separate simple intervals.
    signed = BLOCKS+cap*(DEPTH+1)
    intervals = BLOCKS+cap*(2*DEPTH+1)
    budget = calendar(BLOCKS, 3)-FIRST_COST
    print('shift, allowed error denominator, cap, replies, gross, overflow, net',
          stride, accuracy, cap, calls, *map(float, (gross, overflow, net)))
    print('cuts, signed calls, intervals, seconds/call, ms/cut via mask or intervals',
          unit, signed, intervals, budget//signed,
          float(budget*1000/(signed*unit)), float(budget*1000/(intervals*unit)))
    return net


def threshold(seed, stride, bits=SEED):
    """Encode all inclusive cuts by a single offset and normalized word."""
    shift, low = divmod(seed*stride, 1 << bits)
    exact = (arb(2)**PREFIX)*(arb(2).log()*low/2**bits).exp()
    lead = int(exact.lower().floor().unique_fmpz())
    assert 0 <= shift < stride and 2**PREFIX <= lead < 2**(PREFIX+1)
    assert exact-lead < 2
    return shift, lead


def weight(d, stride, unit, shift, lead):
    exponent = d.bit_length()-1
    blocks, remainder = divmod(exponent, stride)
    beyond = remainder > shift
    if remainder == shift:
        # On an odd index longer than 64 bits the discarded tail is nonzero.
        if exponent > PREFIX:
            assert d & 1
            beyond = (d >> (exponent-PREFIX)) >= lead
        else:
            beyond = (d << (PREFIX-exponent)) > lead
    return max(0, unit-blocks-int(beyond))


def coefficient_check():
    rng = Random(3723)
    cases = 0
    for stride in (1, 3, 13, 26):
        unit = 12
        for seed in (0, 1, 2**SEED-1, *[rng.getrandbits(SEED) for _ in range(10)]):
            shift, lead = threshold(seed, stride)
            cuts = [lead*2**(shift+j*stride)//2**PREFIX for j in range(unit)]
            for cut in cuts:
                for d in (max(1, cut-1), cut, cut+1):
                    if not d & 1:
                        continue
                    exact = sum(d <= c for c in cuts)
                    assert weight(d, stride, unit, shift, lead) == exact
                    # One extended dyadic multiplier instead of a list of cuts.
                    assert exact == sum(d << (stride*j) <= cuts[-1] for j in range(unit))
                    cases += 1
    print('boundary and single-threshold checks', cases)


def parseval():
    """Exact step integration compared with truncated Fourier energy on small inputs."""
    mu, phi = small_weights(128)
    checks = missed = 0
    harmonics = np.arange(1, 257)
    for stride in (1, 2, 4, 7):
        for b in (1, 5, 7, 11, 13, 25, 35, 55):
            indices = np.array([d for d in range(b, 129, b) if gcd(d, 6) == 1 and mu[d]])
            if not len(indices):
                assert not mu[b]
                continue
            values = np.array([mu[d]/d for d in indices])
            slope = (7-np.log2(indices))/stride
            cuts = np.unique(np.r_[0., np.ceil(slope)-slope, 1.])
            midpoint = (cuts[:-1]+cuts[1:])/2
            actual = np.floor(slope[None, :]+midpoint[:, None])@values
            mass = np.diff(cuts)
            mean = slope@values
            assert abs(actual@mass-mean) < 1e-12
            variance = (actual-mean)**2@mass
            # The -1 is essential since all d use the same shift.
            oscillations = np.exp(2j*np.pi*harmonics[:, None]*slope)
            waves = (oscillations-1)@values
            partial = np.sum(abs(waves/harmonics)**2)/(2*np.pi**2)
            assert partial-1e-12 <= variance <= partial+sum(abs(values))**2/(128*np.pi**2)+1e-12
            wrong = np.sum(abs((oscillations@values)/harmonics)**2)/(2*np.pi**2)
            missed += wrong > variance+1e-12
            untwisted = sum(values)
            assert abs(untwisted*b) <= 1+1e-12
            assert abs(waves[0]+untwisted)*phi[b] <= sum(abs(values))*phi[b]+1e-12
            checks += 1
    assert missed > 0
    print('continuous-shift controls, excessive partial sums without correction', checks, missed)


def signed_functional(first, step, d, width, slope, offset):
    """One whole clipped progression with the prescribed sign mask."""
    common = gcd(step, d)
    if first % common:
        return 0
    period = d//common
    start = -(first//common)*pow(step//common, -1, period) % period
    return signed_count(start, period, 0, width, width+1, slope, offset)


def root(wheel, step, first, width, stride, unit, shift, lead, slope, offset):
    """Transpose one truncated inverse using only the short square-root table."""
    limit = (lead << (shift+(unit-1)*stride)) >> PREFIX
    bound = isqrt(limit)
    mu, _ = small_weights(bound)
    assert step % wheel == 0 and gcd(first, wheel) == 1 and wheel % 2 == 0
    base = [d for d in range(1, bound+1) if mu[d] and gcd(d, wheel) == 1]
    calls = 0

    def visit(d):
        nonlocal calls
        calls += 1
        return (weight(d, stride, unit, shift, lead)
                *signed_functional(first, step, d, width, slope, offset))

    total = 2*sum(mu[d]*visit(d) for d in base)
    for a in base:
        for b in base:
            if a*b > limit:
                break
            total -= mu[a]*mu[b]*sum(visit(a*b*c) for c in range(1, limit//(a*b)+1)
                                     if gcd(c, wheel) == 1)
    return total % (4*unit), calls, limit, bound


def row_controls():
    width = WIDTH
    wheel, values = progression(10, 1, width)
    first = values[0]
    for stride, unit, seed, spacing in ((3, 4, 249, 0), (3, 4, 249, 5),
                                         (2, 8, 251, 1), (1, 18, 247, 1)):
        step = wheel*spacing
        slope, offset = 701, 895
        shift, lead = threshold(seed, stride, 8)
        start = process_time()
        observed, calls, limit, bound = root(wheel, step, first, width, stride, unit,
                                              shift, lead, slope, offset)
        elapsed = process_time()-start
        # Independent direct cumulative sieve on each actual toy slot.
        mu, _ = small_weights(limit)
        cuts = [(lead << (shift+j*stride)) >> PREFIX for j in range(unit)]
        scores = [0]*width
        for d in range(1, limit+1):
            if not mu[d] or gcd(d, wheel) != 1:
                continue
            delta = mu[d]*sum(d <= cut for cut in cuts)
            period = d//gcd(step, d)
            if spacing == 1:
                starts = [-first*pow(step, -1, d) % d]
            else:
                starts = [i for i in range(period) if (first+i*step) % d == 0]
            if not starts:
                continue
            for i in range(starts[0], width, period):
                scores[i] += delta
        direct = sum(score if (slope*i+offset) % (width+1) < (width+1)//2 else -score
                     for i, score in enumerate(scores))
        assert observed == direct % (4*unit)
        print('spacing, width, threshold, short table, functional calls, CPU, residue, root bit',
              spacing, width, limit, bound, calls, elapsed, observed,
              ((2*observed+unit)//(2*unit)) % 2)


if __name__ == '__main__':
    with ctx.workprec(192):
        assert supply() < ball(TAPE)
        print('input bytes', (8*START_BITS+2304+BLOCKS*(SEED+2*DEPTH)+7)//8)
        runs = [price(13, 32, 32, 10, 18), price(26, 512, 48, 11, 18)]
        assert min(runs) > arb('.5')
        coefficient_check()
        parseval()
        row_controls()
