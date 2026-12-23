"""One noisy sign per tree split, with two signs per root comparison."""

from collections import Counter
from itertools import product
from math import log, sqrt
from random import Random

from flint import arb, ctx, fmpq

from prime_norm_prefix import LOSS
from prime_norm_window_sampler import calendar, prime_density
from prime_norm_window_sampler_blocks import mask
from prime_norm_window_sampler_bulk import (
    LEVEL_BITS, PROB_BITS, START_BITS, energy_bound, round_weights, weights,
)
from prime_norm_window_sampler_panels import progression
from prime_norm_window_sampler_tree import phases
from prime_norm_window_turns import proof, trial

SCORE = 1 << 24
GRID = 1 << 32


def price(draws, count, bits, level, tolerance_bits):
    two = arb(2)
    high = arb('.041')
    width = count << bits
    assert width <= 2**26
    weight = energy_bound(level)
    denominator = high+(width-1+4*(2**bits-1))*weight
    cap = 2*denominator/arb('.04')
    maximum = (2**bits*cap).sqrt()
    assert maximum < 8192
    epsilon = two**-tolerance_bits
    # The rounding budget covers both normalized coefficients and clock coupling.
    assert 2*maximum*(1/arb(GRID)+two**-80) < two**-17 < epsilon
    keep = 1-(bits+1+arb(count-1).sqrt())*epsilon
    assert 0 < keep < 1
    single = width*high*prime_density(high)*keep**2/denominator
    endpoint_loss = draws*count*two**-39
    net = 1-(1-single)**draws-arb(LOSS.numerator)/LOSS.denominator-endpoint_loss
    tests = draws*(2*(count-1)+bits)
    seeds = count*bits*(bits+1)//2+128*(count+bits)
    remaining = calendar(draws, width, 2*START_BITS+2*(level+PROB_BITS)+seeds)
    print('plan', (draws, count, bits, level, tolerance_bits), 'cap, amplitude, single, net',
          *map(float, (cap, maximum, single, net)))
    print('total signs, seconds per sign, oracle tolerance',
          tests, float(remaining/tests), float(epsilon-two**-17))
    return net


def triangular(t):
    """CDF of the mean of two independent continuous uniforms."""
    if t <= 0:
        return fmpq(0)
    if t >= 1:
        return fmpq(1)
    if 2*t <= 1:
        return 2*t*t
    return 1-2*(1-t)**2


def chance(x, y, error=0):
    total = x+y
    if not total:
        return fmpq(0)
    oriented = x if total > 0 else -x
    return triangular((fmpq(oriented)-error)/abs(total))


def split_checks(stats):
    for x, y in product(range(17), repeat=2):
        first = second = fmpq(0)
        for signed in (y, -y):
            left = chance(x, signed)
            right = chance(signed, x)
            assert left+right == int(x+signed != 0)
            first += left*(x+signed)**2/2
            second += left*(x+signed)**4/2
            if x:
                for error in (fmpq(1, 32), fmpq(1, 2), fmpq(7, 4)):
                    robust = chance(x, signed, error)
                    assert left*max(0, 1-error/x)**2 <= robust <= left
                    stats['noisy split bounds'] += 1
        expected = x*x*(x+y)**2 if x <= y else x**4+5*x*x*y*y-2*x*y**3
        assert first == x*x
        assert second == expected
        assert x*x*(x*x+y*y) <= second <= x*x*(x*x+5*y*y)
        stats['split moments'] += 1
    # A single uniform threshold gives mass 3/2 for a target of mass 1.
    assert fmpq(3**2, 2)*fmpq(1, 3) == fmpq(3, 2)
    assert (9*chance(1, 2)+chance(1, -2))/2 == 1


def laws(values, signs, stats):
    """Exact integration of all thresholds, retaining the guaranteed paths separately."""
    width = len(values)
    samples = []
    first = [fmpq(0)]*width
    second = [fmpq(0)]*width
    inverse = [[fmpq(0)]*width.bit_length() for _ in values]
    for row in signs:
        sums = [0]*width+[a*s for a, s in zip(values, row)]
        for v in range(width-1, 0, -1):
            sums[v] = sums[2*v]+sums[2*v+1]
        ideal = [fmpq(0)]*(2*width)
        guard = [fmpq(0)]*(2*width)
        ideal[1] = guard[1] = fmpq(1)
        for v in range(2, 2*width):
            x, y = sums[v], sums[v ^ 1]
            ideal[v] = ideal[v//2]*chance(x, y)
            guard[v] = guard[v//2]*chance(x, y, fmpq(1, 32))
            assert not ideal[v] or x*sums[v//2] > 0
            assert 0 <= guard[v] <= ideal[v]
        assert sum(ideal[width:]) == int(sums[1] != 0)
        samples.append((abs(sums[1]), guard[width:]))
        for i in range(width):
            mass = ideal[width+i]*sums[1]**2
            first[i] += mass
            second[i] += mass*sums[1]**2
            if mass:
                for j in range(width.bit_length()):
                    inverse[i][j] += mass/abs(sums[(width+i) >> j])
    energy = sum(a*a for a in values)
    for i, a in enumerate(values):
        assert first[i] == len(signs)*a*a
        assert first[i]*energy <= second[i] <= first[i]*(5*energy-4*a*a)
        assert max(inverse[i]) <= len(signs)*abs(a)
        stats['leaf moments'] += 1
        stats['inverse amplitude bounds'] += len(inverse[i])
    return samples


def exhaustive(stats):
    for bits in (2, 3):
        signs = [tuple(1-t for t in row) for row in phases(bits) if all(t % 2 == 0 for t in row)]
        assert len(signs) == 2**(bits*(bits+1)//2)
        if bits == 2:
            for data in product((-1, 0, 1), repeat=4):
                laws(data, signs, stats)
        left = (1, 0, -1, 2, -1, 1, 0, 1)[:2**bits]
        right = (-1, 1, 1, 1, 2, 0, 1, -2)[:2**bits]
        samples = [laws(data, signs, stats) for data in (left, right)]
        total = sum(a*a for a in left+right)
        for g, data in enumerate((left, right)):
            other = samples[1-g]
            for i, a in enumerate(data):
                if abs(a) != 1:
                    continue
                # Exponential race with our root reduced and the other increased.
                probability = fmpq(0)
                for x, guard in samples[g]:
                    own = max(0, 32*x-1)**2
                    for y, _ in other:
                        probability += guard[i]*fmpq(own, own+(32*y+1)**2)
                        stats['root pairs'] += 1
                denominator = total+4*(sum(v*v for v in data)-1)
                bound = (1-fmpq(bits+2, 32))**2/denominator
                assert probability/len(signs)**2 >= bound
                stats['robust leaves'] += 1


def select(clocks, thresholds, read):
    """The only score information comes from the sign callback."""
    winner = 0
    width = 1 << len(thresholds)
    for other in range(1, len(clocks)):
        a, b = clocks[winner], clocks[other]
        ratio = (min(a, b)/max(a, b)).sqrt()
        small = round(float(ratio)*GRID)
        assert abs(ratio-arb(small)/GRID) <= arb(1)/GRID
        alpha, beta = (GRID, small) if a <= b else (small, GRID)
        parent = read(winner, 0, other, 0, width, alpha, beta)
        difference = read(winner, 0, other, 0, width, alpha, -beta)
        if difference != parent:
            winner = other
    lo = 0
    for u in thresholds:
        width //= 2
        decision = read(winner, lo, winner, lo+width, width, GRID-u, -u)
        if decision != parent:
            lo += width
    return winner, lo


def replay(stats):
    """Compare a sign oracle against a separate direct descent on small harmonic panels."""
    rng = Random(29017)
    depth, bits, count, level, side = 6, 3, 4, 47, 16
    width = 1 << bits
    step, sites = progression(depth, 1, count*width*(side-1)+1)
    labels = [trial(n) for n in sites]
    assert all(proof(n, depth) == label for n, label in zip(sites, labels))
    stats['proofs'] += len(sites)
    exact = weights(step, level)
    for start, slope in product(range(side), repeat=2):
        seed = rng.randrange(level << PROB_BITS), rng.randrange(level << PROB_BITS)
        table = round_weights(exact, 24, level, seed, PROB_BITS)
        blocks = []
        for g in range(count):
            values = []
            for i, phase in enumerate(mask(bits, True, rng)):
                j = start+(g*width+i)*slope
                raw = sum(c for d, c in table.items() if sites[j] % d == 0)
                assert not labels[j] or raw == SCORE
                values.append(raw*(1-phase))
            blocks.append(values)
        clocks = [-((arb(2*rng.getrandbits(128)+1)/2**129).log()) for _ in blocks]
        sums = [rng.getrandbits(64)+rng.getrandbits(64)+1 for _ in range(bits)]
        thresholds = [(s+2**32) >> 33 for s in sums]
        # Use the original thresholds and exact scores for the independent control.
        priority = [1/sqrt(float(e)) for e in clocks]
        roots = [abs(sum(block))/SCORE for block in blocks]
        g = max(range(count), key=lambda j: roots[j]*priority[j])
        epsilon = 1/32
        safe = (roots[g]-epsilon)*priority[g] > max(
            (roots[j]+epsilon)*priority[j] for j in range(count) if j != g)
        lo, size = 0, width
        for t in sums:
            size //= 2
            x = sum(blocks[g][lo:lo+size])
            y = sum(blocks[g][lo+size:lo+2*size])
            score = x*2**65-t*(x+y)
            safe &= abs(score) > epsilon*SCORE*2**65
            if score*(x+y) < 0:
                lo += size

        def noisy(a, i, b, j, length, alpha, beta):
            stats['sign calls'] += 1
            v = alpha*sum(blocks[a][i:i+length])+beta*sum(blocks[b][j:j+length])
            answer = 1 if v >= 0 else -1
            if abs(v) <= (epsilon-2**-17)*SCORE*GRID:
                stats['adversarial flips'] += 1
                return -answer
            return answer

        selected = select(clocks, thresholds, noisy)
        if safe:
            assert selected == (g, lo)
            stats['guaranteed paths'] += 1
        stats['different paths'] += int(selected != (g, lo))
        stats['panels'] += 1
    assert stats['sign calls'] == side**2*(2*(count-1)+bits)
    assert stats['guaranteed paths'] and stats['adversarial flips'] and stats['different paths']


if __name__ == '__main__':
    checks = Counter()
    with ctx.workprec(200):
        for plan, floor in (((3, 12, 21, LEVEL_BITS, 10), '.51150'),
                            ((4, 16, 20, LEVEL_BITS, 8), '.55849'),
                            ((4, 128, 19, 57_000_000, 13), '.50243')):
            assert price(*plan) > arb(floor)
        split_checks(checks)
        exhaustive(checks)
        replay(checks)
    print('checks', dict(checks))
