"""A common step and rational shifts for the prime sampler, with no prime independence."""

from fractions import Fraction
from itertools import product
from math import comb, gcd, prod
from random import Random
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from prime_norm_prefix import H, LOSS
from prime_norm_window_sampler import PRIMARY, REPLAY, SQUARE, prime_density
from prime_norm_window_sampler_bulk import LEVEL_BITS, START_BITS, WHEEL_BITS
from prime_norm_window_sampler_dither import LEVEL
from prime_norm_window_sampler_fft import small_weights
from prime_norm_window_sampler_log import DEBIT
from prime_norm_window_sampler_occupancy import V_MIN, V_MAX
from prime_norm_window_sampler_panels import progression
from prime_norm_window_sampler_smooth import effective
from prime_norm_window_sampler_stages import ball
from prime_norm_window_turns import proof

SHORTEN = 40
DENOM_BITS = 42
JITTER_BITS = 20
DENOM_TRIES = 2048
FIXED_ENERGY = '3.751279e-7'
DENOMS = (4_398_046_511_329, 4_398_046_612_237)


def mixing():
    two = arb(2)
    low = 1 << DENOM_BITS
    count = 2*low/arb(2*low).log()-arb('1.25506')*low/arb(low).log()
    bias = (START_BITS//DENOM_BITS)/count+arb.pi()/2**JITTER_BITS
    abort = (1-2*count/low)**DENOM_TRIES
    assert count > 105_513_235_287 and bias < arb('.000052415')
    assert abort < two**-140 and all(fmpz(q).is_prime() for q in DENOMS)
    assert all(low <= q < 2*low for q in DENOMS)
    print('denominator count lower, bias upper, abort upper',
          *map(float, (count, bias, abort)))
    return bias, abort


def integer_bound(rows, mass, mean, modulus):
    """Support the integer interpolation by one decreasing affine minorant."""
    def h(k):
        return 1-(1-mass/k)**rows

    whole = int(mass.floor().unique_fmpz())
    k = int(mean.floor().unique_fmpz())
    assert k > whole and k >= (rows+1)*mass/2
    assert modulus % 2 == 0 and k+1 <= modulus//2
    left = h(k)
    slope = h(k+1)-left
    assert slope < 0 and left+(modulus-k)*slope < 0
    for j in range(whole+1, k):
        assert left+(j-k)*slope < h(j)
    if whole:
        feasible = 2*whole+1-whole*(whole+1)/mass
        assert whole < feasible < whole+1
        assert left+(feasible-k)*slope < 1
    return left+(mean-k)*slope


def plan(rows, width, level, modulus, bias, abort):
    assert rows <= 4 and width <= 2**26 and width > 1
    two = arb(2)
    assert 110_730_949+3+2**21+START_BITS+28 < H-30
    lo = prime_density(arb(V_MAX))
    hi = 1/(arb(V_MIN)*(H-34)*two.log())+two**-180
    assert lo > two**-24 and H//2+30-START_BITS < -180
    bits = LEVEL if level == 'fixed' else LEVEL_BITS
    end_error = (1+width*two**-SHORTEN)*(1+2*bits*two.log())
    end_error *= two**(2*bits-START_BITS+SHORTEN)/lo
    assert end_error < two**-107
    if level == 'fixed':
        raw = arb(FIXED_ENERGY)
    else:
        assert level > 26
        raw = 1/(arb(V_MIN)*effective(level)*two.log())
    c = raw*(1+two**-WHEEL_BITS)*(1+two**-107)
    mass = width*lo
    mean = 1+(width-1)*c*hi/lo
    gross = integer_bound(rows, mass, mean, modulus)
    sampling = (rows-1)*(bias/4+abort+two**(DENOM_BITS+1-192))
    sampling += (rows+1)*two**-SHORTEN+rows*width*two**-128
    net = gross-sampling-ball(LOSS+DEBIT)
    assert net > arb('.5')
    tape_bits = 2*START_BITS-SHORTEN+rows*128
    tape_bits += (rows-1)*(DENOM_TRIES*DENOM_BITS+192+JITTER_BITS)
    remaining = 290*86400-10_800-120-Fraction(rows*width, 1000)-(rows*PRIMARY+REPLAY)*SQUARE
    print('rows, width, level, tape cap (bytes), mass, mean, net, seconds left',
          rows, width, level, (tape_bits+7)//8, *map(float, (mass, mean, net, remaining)))
    count = two**52/(52*two.log())-203_280_221
    replies = rows*(width-1).bit_length()
    print('modulus, replies, whole seconds per reply, pooled ns per public prime at 52',
          modulus, replies, remaining//replies, float(ball(remaining)*10**9/count))


def transition(x, y, q, a, b):
    quotient, r = divmod(y*a, q)
    wrap, following = divmod(x+quotient+b, y)
    u, v = a-wrap*q, q*b-r
    assert q*(following-x) == u*y+v
    return following, u, v


def check_walk():
    """Exhaust small cyclic walks, including denominator resonances."""
    comparisons = resonances = trials = 0
    for y, jitter in product(range(13, 60), (2, 4, 16, 32)):
        moduli = (5, 7, 11)
        histogram = np.zeros(y)
        for q in moduli:
            for a, b in product(range(q), range(jitter)):
                index, _, _ = transition(0, y, q, a, b)
                histogram[index] += 1/(len(moduli)*q*jitter)
                for x in (0, 1, y-1):
                    transition(x, y, q, a, b)
                    trials += 1
        transform = np.fft.fft(histogram)
        assert abs(transform[0]-1) < 1e-12
        for k in range(1, y//2+1):
            exact = sum(k % q == 0 for q in moduli)/len(moduli)
            resonances += int(exact > 0)
            # Check the approximation before and after the jitter convolution.
            phase = sum(np.exp(2j*np.pi*k*b/y) for b in range(jitter))/jitter
            assert abs(transform[k].conjugate()-exact*phase) <= np.pi/jitter+1e-12
            comparisons += 1
    print('shift identities, Fourier modes, resonances', trials, comparisons, resonances)


def locate(prefix, modulus, numerator, denominator):
    """One modular prefix comparison per split, including on wrapped counts."""
    lo, hi = 0, len(prefix)-1
    total = prefix[hi] % modulus
    calls = 0
    while hi-lo > 1:
        mid = (lo+hi)//2
        if denominator*(prefix[mid] % modulus) > numerator*total:
            hi = mid
        else:
            lo = mid
        calls += 1
    return lo, calls


def prefix_controls():
    checks = overflows = errors = 0
    for width, modulus in ((8, 6), (11, 8)):
        for flags in product(range(2), repeat=width):
            prefix = [0]
            for bit in flags:
                prefix.append(prefix[-1]+bit)
            marked = [i for i, bit in enumerate(flags) if bit]
            for index in range(max(1, len(marked))):
                slot, calls = locate(prefix, modulus, index, max(1, len(marked)))
                assert calls <= (width-1).bit_length()
                checks += 1
                if not marked:
                    assert slot == width-1
                elif len(marked) < modulus:
                    assert slot == marked[index]
                else:
                    overflows += 1
                    errors += slot != marked[index]
    assert errors
    print('prefix searches, wrapped cases, wrong ranks under wrapping', checks, overflows, errors)


MOMENT_WEIGHTS = (1, 4, 2, 4, 4)


def odd_factorial(n):
    """Odd unit of n! modulo eight. Each complete block of eight contributes one."""
    value = 1
    while n:
        value = value*(1, 1, 1, 3, 3, 7, 7, 1)[n % 8] % 8
        n //= 2
    return value


def binomial8(n, k):
    if n < 0:
        return (-1)**k*binomial8(k-1-n, k) % 8
    if k > n:
        return 0
    order = k.bit_count()+(n-k).bit_count()-n.bit_count()
    if order >= 3:
        return 0
    return (2**order*odd_factorial(n)*odd_factorial(k)*odd_factorial(n-k)) % 8


def moment_check():
    rng = Random(219_000_040)
    exact = full = 0
    for unit in (2, 4, 8, 16, 32, 64, 2**22):
        orders = [2*unit-1+j*unit//2 for j in range(5)]
        if unit < 2**22:
            scores = range(-8*unit, 8*unit)
        else:
            scores = [(2*t+1)*unit+j for t in range(-8, 9)
                      for j in (-unit, -unit//2, -1, 0, 1, unit//2)]
            scores += [rng.randrange(-2**64, 2**64) for _ in range(512)]
        misses = [0]*5
        for value in scores:
            n = value+unit-1
            moments = [binomial8(n, k) for k in orders]
            if unit < 2**22:
                for k, observed in zip(orders, moments, strict=True):
                    true = comb(n, k) if n >= 0 else (-1)**k*comb(k-1-n, k)
                    assert observed == true % 8
                    exact += 1
            else:
                full += 1
            terms = [a*b for a, b in zip(moments, MOMENT_WEIGHTS, strict=True)]
            assert sum(terms) % 8 == int(value % (2*unit) == unit)
            for j, term in enumerate(terms):
                misses[j] += int(term % 8 != 0)
        assert all(misses)
    print('exact binomials, full-order marks, omissions on full orders', exact, full, misses)


def check_selection():
    """Compare actual stopped walks with independent starts on tiny prime rows."""
    _, labels = progression(7, 5, 1024)
    flags = [int(fmpz(n).is_prime()) for n in labels]
    assert all(proof(n, 7) == p for n, p in zip(labels, flags, strict=True))
    checks = 0
    for y in (32, 47, 65, 79):
        increment = np.zeros(y)
        for q in (5, 7, 11):
            for a, b in product(range(q), range(8)):
                dest, _, _ = transition(0, y, q, a, b)
                increment[dest] += 1/(3*q*8)
        matrix = increment[(np.arange(y)[None, :]-np.arange(y)[:, None]) % y]
        second = max(abs(np.fft.fft(increment)[1:]))
        assert abs(np.linalg.svd(matrix, compute_uv=False)[1]-second) < 1e-12
        for width, depth in product((2, 4, 12), (3, 7, 19, 43)):
            live = [all(n % k for k in range(2, depth+1)) for n in labels]
            fail = []
            total = pairs = wins = 0
            for x in range(y):
                positions = range(x, x+width*y, y)
                primes = sum(flags[i] for i in positions)
                count = sum(live[i] for i in positions)
                assert primes <= count
                total += primes
                pairs += primes*(count-1)
                rate = Fraction(primes, count) if count else Fraction(0)
                wins += rate
                fail.append(float(1-rate))
            if total:
                t = 1+Fraction(pairs, total)
                k = int(t)
                assert wins >= total*(2*k+1-t)/(k*(k+1))
            miss = np.array(fail)
            state = miss.copy()
            for rows in (2, 3, 4):
                state = miss*(matrix @ state)
                independent = (1-float(wins/y))**rows
                assert abs(independent-state.mean()) <= (rows-1)*second/4+1e-12
                checks += 1
    print('toy labels, true primes, stopped-walk comparisons', len(labels), sum(flags), checks)


def row_starts(x, y, steps):
    starts = [x]
    coefficients = []
    for q, a, b in steps:
        x, u, v = transition(x, y, q, a, b)
        starts.append(x)
        coefficients.append((q, u, v))
    return starts, coefficients


def shared_roots(d, step, first, wheel, shifts, multiplier):
    """One inverse for all valid rows. The caller handles singular periods."""
    inv = pow(step*multiplier, -1, d)
    root = -first*multiplier*inv % d
    yield root
    for q, u, v in shifts:
        root = (root-(u*step+v*wheel)*(multiplier//q)*inv) % d
        yield root


def miniature():
    """Direct row construction and signed sums from one joint traversal."""
    tiny = (9, 7, 4, 6, [(5, 3, 0), (7, 6, 1)])
    long = (12, 32_767, 20_111, 30_037, [(37, 31, 17), (41, 1, 24)])
    for depth, width, x, y, steps in (tiny, long):
        wheel, labels = progression(depth, 1, 1)
        base = labels[0]
        starts, shifts = row_starts(x, y, steps)
        multiplier = prod(q for q, _, _ in shifts)
        step = y*wheel
        first = base+wheel*x
        assert first+step*width+wheel*y < 3**(3*depth)
        unit, stride = (4, 4) if width == 7 else (8, 2)
        cuts = [1 << (stride*j+stride//2) for j in range(unit)]
        top = cuts[-1]
        before = process_time()
        mu, _ = small_weights(top)
        signed = [[0]*width for _ in starts]
        clear = [bytearray([1])*width for _ in starts]
        common = singular = visits = 0
        for d in range(1, top+1, 2):
            if not mu[d] or gcd(d, wheel) != 1:
                continue
            weight = mu[d]*(unit-((d-1).bit_length()+stride//2-1)//stride)
            if gcd(d, step*multiplier) == 1:
                common += 1
                roots = shared_roots(d, step, first, wheel, shifts, multiplier)
                intervals = [range(r, width, d) for r in roots]
            else:
                singular += 1
                intervals = []
                g = gcd(d, step)
                for start in starts:
                    a = base+wheel*start
                    if a % g:
                        intervals.append(range(0))
                    else:
                        period = d//g
                        root = -(a//g)*pow(step//g, -1, period) % period
                        intervals.append(range(root, width, period))
            for slots, flags, indices in zip(signed, clear, intervals, strict=True):
                for i in indices:
                    slots[i] += weight
                    if d > 1:
                        flags[i] = 0
                    visits += 1
        elapsed = process_time()-before

        # Independent expansion with each true start and every literal cutoff.
        expected = [[0]*width for _ in starts]
        check = [bytearray([1])*width for _ in starts]
        for cut in cuts:
            for d in range(1, cut+1):
                if not mu[d] or gcd(d, wheel) != 1:
                    continue
                period = d//gcd(d, step)
                for j, start in enumerate(starts):
                    initial = base+wheel*start
                    if initial % gcd(d, step):
                        continue
                    root = -(initial//gcd(d, step))*pow(step//gcd(d, step), -1, period) % period
                    for i in range(root, width, period):
                        expected[j][i] += mu[d]
                        if d > 1:
                            check[j][i] = 0
        assert signed == expected and clear == check
        assert common > 0 and singular > 0
        marks = [[i for i, word in enumerate(line) if word % (2*unit) == unit]
                 for line in signed]
        for j, start in enumerate(starts):
            moments = [0]*5
            count = 0
            for i in range(width):
                n = signed[j][i]+unit-1
                for t in range(5):
                    moments[t] += binomial8(n, 2*unit-1+t*unit//2)
                count += signed[j][i] % (2*unit) == unit
                assert sum(a*b for a, b in zip(moments, MOMENT_WEIGHTS, strict=True)) % 8 == count % 8
                if clear[j][i]:
                    assert signed[j][i] == unit
                if width == 7:
                    n = base+wheel*(start+i*y)
                    direct = sum(mu[d]*sum(d <= c for c in cuts)
                                 for d in range(1, top+1) if n % d == 0)
                    assert signed[j][i] == direct
                    assert proof(n, depth) == bool(fmpz(n).is_prime())
        print('width, top, shared, singular, visits, marked, clear, CPU',
              width, top, common, singular, visits, list(map(len, marks)),
              list(map(sum, clear)), elapsed)


if __name__ == '__main__':
    with ctx.workprec(192):
        rates = mixing()
        for parameters in ((3, 7_000_000, 'fixed', 10), (3, 6_700_000, 'fixed', 8),
                           (4, 2**22, 'fixed', 6), (3, 6_000_000, 72_000_000, 8),
                           (2, 2**26, 74_000_000, 64)):
            plan(*parameters, *rates)
    check_walk()
    prefix_controls()
    moment_check()
    check_selection()
    miniature()
