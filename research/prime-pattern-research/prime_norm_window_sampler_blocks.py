"""Draw from disjoint phase trees using signed sums and one-child descent."""

from collections import Counter
from fractions import Fraction
from random import Random
from time import perf_counter

from flint import arb, ctx

from prime_norm_prefix import LOSS
from prime_norm_window_sampler import calendar, prime_density
from prime_norm_window_sampler_bulk import (
    LEVEL_BITS, PROB_BITS, START_BITS, energy_bound, progression_terms, round_weights, weights,
)
from prime_norm_window_sampler_panels import progression
from prime_norm_window_sampler_tree import path_law, phases
from prime_norm_window_turns import proof, trial


def tilted(energy, slope, bits, real):
    """Averaged tilted second moment after successive independent sibling shifts."""
    for level in range(bits):
        off = (1 << level)*slope
        energy += off+(4 if real else 2)*energy*off/(energy+off)
    return energy


def price(draws, count, bits, real, level_bits=LEVEL_BITS):
    weighted = energy_bound(level_bits)
    two = arb(2)
    high = arb('.041')
    size = 2**bits
    width = count*size
    assert width <= 2**26
    second = tilted(high, weighted, bits, real)
    denominator = second+(width-size)*weighted
    one = width*high*prime_density(high)/denominator
    rounding = draws*(count-1+bits)*two**-128
    net = 1-(1-one)**draws-arb(LOSS.numerator)/LOSS.denominator-rounding
    assert net > arb('.5')
    # One bit per mixed coefficient, one or two per linear coefficient.
    mask_bits = bits*(bits-1)//2+(1 if real else 2)*bits
    random_bits = 2*START_BITS+2*(level_bits+PROB_BITS)+count*mask_bits+128*(1+bits)
    queries = draws*(count+bits)
    seconds = calendar(draws, width, random_bits)
    # Any answer is allowed once T exceeds twice the denominator divided by V.
    cap = 2*denominator/arb('.04')
    signed_bits = 1
    while two**(signed_bits-1) <= 2**24*(size*cap).sqrt():
        signed_bits += 1
    print('real, level bits, draws, blocks, depth, slots each draw, signed bits, queries',
          real, level_bits, draws, count, bits, width, signed_bits, queries)
    print('tilted, denominator, cap, single, net, seconds/query',
          *map(float, (second, denominator, cap, one, net, seconds/queries)))


def block_law(left, right, phase_rows, real):
    """Exact probabilities for all independent pairs of non-identical four-site blocks."""
    stats = Counter()
    first = [path_law(left, row, stats) for row in phase_rows]
    second = [path_law(right, row, stats) for row in phase_rows]
    total = sum(a*a for a in left+right)
    for paths, other, data in ((first, second, left), (second, first, right)):
        for index, weight in enumerate(data):
            if not weight:
                continue
            successes = sum(b*law[index]/(b+c) for b, law in paths if b for c, _ in other)
            actual = successes/len(phase_rows)**2
            correction = (4 if real else 2)*(sum(v*v for v in data)-weight**2)
            rhs = Fraction(weight*weight, total+correction)
            assert actual*rhs.denominator >= rhs.numerator
            stats['block leaf checks'] += 1
    return stats['block leaf checks']


def mask(bits, real, rng):
    """Append blocks by bit. Each mixed coefficient contributes a Boolean sign."""
    values = [0]
    for j in range(bits):
        linear = 2*rng.randrange(2) if real else rng.randrange(4)
        cross = rng.randrange(1 << j)
        other = [(v+linear+2*(i & cross).bit_count()) % 4 for i, v in enumerate(values)]
        values.extend(other)
    return values


def direct(values, phase, lo, hi):
    axes = ((1, 0), (0, 1), (-1, 0), (0, -1))
    return tuple(sum(axes[phase[i]][axis]*values[i] for i in range(lo, hi))
                 for axis in (0, 1))


def centered(value, bits):
    half = 1 << (bits-1)
    return (value+half) % (2*half)-half


def read(terms, phase, lo, hi, stats, signed_bits):
    """Use progressions clipped to the requested interval, with signed integer buckets."""
    counts = [0]*4
    for (start, period), coefficient in terms.items():
        origin = lo+(start-lo) % period
        for index in range(origin, hi, period):
            counts[phase[index]] += coefficient
            stats['phase visits'] += 1
    stats['pooled calls'] += 1
    return (centered(counts[0]-counts[2], signed_bits),
            centered(counts[1]-counts[3], signed_bits))


def choose(sums, rng):
    masses = [x*x+y*y for x, y in sums]
    total = sum(masses)
    if not total:
        return None
    draw = rng.randrange(1 << 128)
    end = 0
    for index, mass in enumerate(masses):
        end += mass
        if draw*total < end << 128:
            return index
    raise AssertionError('last cumulative interval missed')


def replay(depth, side, count, bits, level, real, stats):
    rng = Random(71*level+bits)
    width = 1 << bits
    signed_bits = 6+bits+2
    step, sites = progression(depth, 1, count*width*(side-1)+1)
    assert sites[0] > level
    labels = [trial(n) for n in sites]
    exact = weights(step, level)
    positives = chosen = 0
    for x in range(side):
        for slope in range(side):
            seed = rng.randrange(level << PROB_BITS), rng.randrange(level << PROB_BITS)
            table = round_weights(exact, 6, level, seed, PROB_BITS)
            roots = []
            blocks = []
            for block in range(count):
                phase = mask(bits, real, rng)
                start = x+slope*width*block
                terms = progression_terms(sites[start], slope*step, table, stats)
                values = []
                for i in range(width):
                    idx = start+i*slope
                    a = sum(c for d, c in table.items() if sites[idx] % d == 0)
                    assert not labels[idx] or a == 64
                    values.append(a)
                    positives += labels[idx]
                root = read(terms, phase, 0, width, stats, signed_bits)
                assert root == direct(values, phase, 0, width)
                stats['short aliases'] += int(any(centered(v, 7) != v for v in root))
                assert not real or root[1] == 0
                roots.append(root)
                blocks.append((terms, phase, values))
            selected = choose(roots, rng)
            if selected is None:
                stats['zero panels'] += 1
                continue
            value = roots[selected]
            terms, phase, values = blocks[selected]
            lo, hi = 0, width
            while hi-lo > 1:
                mid = (lo+hi)//2
                left = read(terms, phase, lo, mid, stats, signed_bits)
                right = (centered(value[0]-left[0], signed_bits),
                         centered(value[1]-left[1], signed_bits))
                assert left == direct(values, phase, lo, mid)
                assert right == direct(values, phase, mid, hi)
                stats['child subtractions'] += 1
                branch = choose([left, right], rng)
                assert branch is not None
                if branch == 0:
                    hi, value = mid, left
                else:
                    lo, value = mid, right
            index = x+slope*(selected*width+lo)
            assert values[lo] and proof(sites[index], depth) == labels[index]
            chosen += labels[index]
            stats['selections'] += 1
    trials = side**2
    print('depth, real, blocks, bits, level, trials, sample baseline and draws',
          depth, real, count, bits, level, trials, positives/(trials*width*count), chosen/trials)


def scale_check():
    """Measure acquisition separately from a reference sweep on synthetic small inputs."""
    rng = Random(719)
    width = 4096
    for level in (32, 128, 512, 2048):
        start = perf_counter()
        exact = weights(56, level)
        seed = rng.randrange(level << PROB_BITS), rng.randrange(level << PROB_BITS)
        table = round_weights(exact, 24, level, seed, PROB_BITS)
        setup = perf_counter()-start
        start = perf_counter()
        phase = mask(12, False, rng)
        stats = Counter()
        terms = progression_terms(10000013, 56*37, table, stats)
        result = read(terms, phase, 0, width, stats, 39)
        elapsed = perf_counter()-start
        direct_sum = [sum(c for d, c in table.items() if n % d == 0)
                      for n in range(10000013, 10000013+56*37*width, 56*37)]
        assert result == direct(direct_sum, phase, 0, width)
        print('level, coefficients, visits, setup and read milliseconds', level, len(table),
              stats['phase visits'], round(1000*setup, 3), round(1000*elapsed, 3))


if __name__ == '__main__':
    with ctx.workprec(200):
        for plan in ((2, 32, 21, False), (3, 6, 21, False), (3, 9, 21, True),
                     (4, 5, 20, False), (4, 7, 20, True), (4, 64, 20, False, 57_000_000)):
            price(*plan)
    controls = [s for s in phases(2) if (s[3]-s[1]-s[2]) % 2 == 0]
    cases = [((1, 1, -1, 0), (2, 1, 0, -4)), ((2, 0, 0, 0), (1, 1, 1, 1))]
    for real in (False, True):
        rows = [s for s in controls if not real or all(t % 2 == 0 for t in s)]
        assert len(rows) == (8 if real else 32)
        print('real, exact block checks', real, sum(block_law(a, b, rows, real) for a, b in cases))
    totals = Counter()
    for setting in ((5, 8, 3, 3, 16), (6, 16, 3, 4, 32), (7, 12, 4, 5, 64)):
        for real_only in (False, True):
            replay(*setting, real_only, totals)
    assert totals['short aliases'] and totals['zero panels']
    print('measurements', dict(totals))
    scale_check()
