"""Exact moment checks and table-free traversal of quadrant-rounded chirps."""

from collections import Counter
from itertools import product
from math import gcd
from random import Random

import numpy as np
from flint import arb, ctx, fmpq

from prime_norm_prefix import LOSS
from prime_norm_window_sampler import calendar, prime_density
from prime_norm_window_sampler_blocks import centered, tilted
from prime_norm_window_sampler_bulk import LEVEL_BITS, PROB_BITS, START_BITS, energy_bound
from prime_norm_window_sampler_tree import path_law


def offsets(bits, precision, mode):
    """Numerators of the angular offsets, starting at the least significant bit."""
    if mode == 'none':
        return [range(1)]*bits
    if mode == 'full':
        return [range(1 << precision)]*bits
    assert mode == 'short'
    # At the split with q bits left, the two low Fourier modes agree mod four.
    # The additional q-1 bits then force their difference to vanish mod 2^(q+1).
    return [range(0, 1 << (precision-2), 1 << (precision-q-1))
            for q in range(bits, 0, -1)]


def digital(index, weights):
    return sum(w for j, w in enumerate(weights) if index & (1 << j))


def phase_histogram(bits, precision, mode):
    """Enumerate every seed, grouping the four global rotations of the chips."""
    width, grid = 1 << bits, 1 << precision
    assert bits <= 3 and precision <= 7
    # Restrict gamma to one quadrant. Every omitted rotation has the same path law.
    gamma, u, v = np.indices((grid//4, grid, grid), dtype=np.int32).reshape(3, -1)
    base = [gamma+u*i+v*i*i for i in range(1, width)]
    counts = np.zeros(4**(width-1), dtype=np.int64)
    choices = offsets(bits, precision, mode)
    for weights in product(*choices):
        code = np.zeros(len(gamma), dtype=np.int32)
        for i, polynomial in enumerate(base, start=1):
            quadrant = ((polynomial+digital(i, weights)) >> (precision-2)) & 3
            code |= quadrant << (2*(i-1))
        counts += np.bincount(code, minlength=len(counts))
    expected = grid**3
    for choices_at_bit in choices:
        expected *= len(choices_at_bit)
    assert 4*int(counts.sum()) == expected
    # A low-bit-first descent is an ordinary tree on bit-reversed addresses.
    order = [int(format(i, f'0{bits}b')[::-1], 2) for i in range(width)]
    rows = []
    for code in np.flatnonzero(counts).tolist():
        phase = [0]+[(code >> (2*j)) & 3 for j in range(width-1)]
        rows.append(([phase[i] for i in order], 4*int(counts[code])))
    print('tree, precision, offsets, seeds, grouped masks', bits, precision, mode,
          expected, len(rows))
    return order, rows, expected


def squared_sum(values, phase):
    real = sum(a for a, j in zip(values, phase) if j == 0)
    real -= sum(a for a, j in zip(values, phase) if j == 2)
    imag = sum(a for a, j in zip(values, phase) if j == 1)
    imag -= sum(a for a, j in zip(values, phase) if j == 3)
    return real*real+imag*imag


def moments(data, distribution, stats, control=False):
    order, rows, size = distribution
    values = [data[i] for i in order]
    width = len(values)
    half = width//2
    first = [fmpq(0)]*width
    second = [fmpq(0)]*width
    cross = [fmpq(0)]*width
    for phase, count in rows:
        mass, law = path_law(values, phase, stats)
        x = squared_sum(values[:half], phase[:half])
        y = squared_sum(values[half:], phase[half:])
        for i, prob in enumerate(law):
            if prob:
                weight = count*prob
                first[i] += weight*mass
                second[i] += weight*mass**2
                # prob = x*h/(x+y) for a target on the left, and vice versa.
                cross[i] += weight*(x+y)*(y if i < half else x)
    energy = sum(a*a for a in values)
    for i, a in enumerate(values):
        assert first[i] == size*a*a
        if control:
            continue
        sibling = values[half:] if i < half else values[:half]
        assert cross[i] == size*a*a*sum(b*b for b in sibling)
        bound = fmpq(a*a)
        span = 1
        while span < width:
            start = (i ^ span) & -span
            other = sum(v*v for v in values[start:start+span])
            if bound+other:
                bound += other+2*bound*other/(bound+other)
            span *= 2
        assert size*a*a*energy <= second[i] <= size*a*a*bound
        stats['leaf triples'] += 1
    return cross[0]/size


def exhaustive():
    stats = Counter()
    wrong = moments([1]*4, phase_histogram(2, 7, 'none'), stats, control=True)
    assert wrong == fmpq(8497, 4096)
    print('cross without offsets, required', wrong, 2)
    for mode in ('full', 'short'):
        dist = phase_histogram(2, 4, mode)
        for data in product((-1, 0, 1), repeat=4):
            moments(data, dist, stats)
    dist = phase_histogram(3, 6, 'short')
    for data in ((1,)*8, (2, 0, -1, 3, 0, -4, 1, 2), (1, -1, 1, -1, 2, 0, 0, 1)):
        moments(data, dist, stats)
    print('exact leaf checks', dict(stats))


def clipped(start, period, lo, hi, residue, stride):
    """Intersect a clipped progression with a node specified by its low index bits."""
    common = gcd(stride, period)
    if (residue-start) % common:
        return range(0)
    reduced = stride//common
    shift = (residue-start)//common*pow(period//common, -1, reduced) % reduced
    jump = period*reduced
    return range(lo+(start+shift*period-lo) % jump, hi, jump)


def walk(indices, seed, precision, stats):
    """Generate the requested chips with two modular differences and changed bits."""
    if not indices:
        return
    gamma, u, v, weights = seed
    mask = (1 << precision)-1
    first, jump = indices.start, indices.step
    angle = (gamma+u*first+v*first*first+digital(first, weights)) & mask
    increment = jump*(u+v*(2*first+jump)) & mask
    curvature = (2*v*jump*jump) & mask
    previous = first
    for index in indices:
        if index != first:
            angle = (angle+increment) & mask
            increment = (increment+curvature) & mask
            changed = previous ^ index
            while changed:
                bit = changed & -changed
                weight = weights[bit.bit_length()-1]
                angle += weight if index & bit else -weight
                changed -= bit
                stats['bit changes'] += 1
            angle &= mask
        yield angle >> (precision-2)
        previous = index


def traversal():
    rng = Random(71903)
    stats = Counter()
    axes = ((1, 0), (0, 1), (-1, 0), (0, -1))
    for bits in (5, 8, 12, 20, 21):
        width = 1 << bits
        for mode in ('short', 'full'):
            precision = 2*bits+(3 if mode == 'full' else 0)
            grid = 1 << precision
            weights = [rng.choice(options) for options in offsets(bits, precision, mode)]
            gamma, u, v = (rng.randrange(grid) for _ in range(3))
            seed = gamma, u, v, weights
            for trial in range(128):
                # Use small clipped intervals even at the full address widths.
                lo = rng.randrange(width)
                hi = min(width, lo+rng.randrange(1, 513))
                period = 1 if trial % 7 == 0 else rng.randrange(1, 60)
                stride = 1 << rng.randrange(min(bits, 6))
                start, residue = rng.randrange(period), rng.randrange(stride)
                target = [i for i in range(lo, hi)
                          if i % period == start and i % stride == residue]
                nodes = []
                for offset, step in ((residue, stride), (residue, 2*stride),
                                     (residue+stride, 2*stride)):
                    indices = clipped(start, period, lo, hi, offset, step)
                    assert list(indices) == [i for i in target if i % step == offset]
                    stats['empty'] += int(not indices)
                    counts = [0]*4
                    for i, chip in zip(indices, walk(indices, seed, precision, stats), strict=True):
                        raw = gamma+u*i+v*i*i
                        assert chip == ((raw+digital(i, weights)) % grid)*4//grid
                        stats['omitted offsets'] += int(chip != raw % grid*4//grid)
                        counts[chip] += 1
                        stats['chips'] += 1
                    nodes.append(tuple(sum(counts[k]*axes[k][axis] for k in range(4))
                                       for axis in (0, 1)))
                coefficient = rng.randrange(-2**24, 2**24+1)
                for parent, left, right in zip(*nodes):
                    a, b = centered(coefficient*parent, 39), centered(coefficient*left, 39)
                    assert centered(a-b, 39) == coefficient*right
                    stats['short aliases'] += int(centered(a-b, 24) != coefficient*right)
                stats['child subtractions'] += 1
    assert stats['empty'] and stats['short aliases'] and stats['omitted offsets']
    print('traversal', dict(stats))


def price(draws, count, bits, level):
    width = count << bits
    slope = energy_bound(level)
    high = arb('.041')
    denominator = tilted(high, slope, bits, False)+(width-2**bits)*slope
    one = width*high*prime_density(high)/denominator
    net = 1-(1-one)**draws-arb(LOSS.numerator)/LOSS.denominator
    net -= draws*(count-1+bits)*arb(2)**-128
    assert net > arb('.5')
    cap = 2*denominator/arb('.04')
    maximum = 2**24*(2**bits*cap).sqrt()
    signed = 1
    while 2**(signed-1) <= maximum:
        signed += 1
    calls = draws*(count+bits)
    fixed = 2*START_BITS+2*(level+PROB_BITS)+128*(1+bits)
    previous = 2*bits+bits*(bits-1)//2
    short = 3*(2*bits)+bits*(bits-1)//2
    full = (bits+3)*(2*bits+3)
    print('plan, signed component bits, queries, packed reply bytes, net',
          (draws, count, bits, level), signed, calls, (2*signed*calls+7)//8, float(net))
    for seed in (short, full):
        remaining = calendar(draws, width, fixed+count*seed)
        print('seed bits, added bits per block, seconds per call',
              seed, seed-previous, float(remaining/calls))


if __name__ == '__main__':
    with ctx.workprec(200):
        for plan in ((2, 32, 21, LEVEL_BITS), (3, 6, 21, LEVEL_BITS),
                     (4, 5, 20, LEVEL_BITS), (4, 64, 20, 57_000_000)):
            price(*plan)
    exhaustive()
    traversal()
