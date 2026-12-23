"""One-bit folded queries for integer staircase Möbius weights on a line."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb, gcd
from random import Random

from flint import arb, ctx

from prime_norm_prefix import LOSS
from prime_norm_window_sampler import calendar
from prime_norm_window_sampler_bulk import LEVEL_BITS, START_BITS
from prime_norm_window_sampler_fft import small_weights
from prime_norm_window_sampler_fold import GRID, ball, law, probability, signed_count
from prime_norm_window_sampler_implicit import reciprocal
from prime_norm_window_sampler_panels import progression
from prime_norm_window_sampler_stair import (
    MANTISSA, UNIT, arithmetic, coordinates, fractional_code, lookup, octave,
)
from prime_norm_window_turns import proof, trial


SHIFT = 14
QUARTER = 1 << 40
CURVATURE = 6
PRECISION = 128


def codebook(quarter, low):
    """One common law and orientation factor for both possible prime scales."""
    upper = F(quarter, low)
    lower = F(quarter, low+1)
    counts = law(upper, CURVATURE)
    factor = int(lower)
    assert 0 < factor <= lower < upper < min(counts)
    assert 3*lower/max(counts) > F(3, 2)
    # Check the right-hand tail strictly after every threshold jump.
    for c in counts:
        tail = sum(mass for i, mass in counts.items() if i > c)
        target = 1-CURVATURE*(1-upper/c)**2
        assert 0 <= F(tail, GRID)-max(0, target) < F(1, GRID)
    return lower, counts, factor


def price(offset):
    draws, bits, blocks = 4, 15, 176
    width = blocks << bits
    noise, high = arithmetic(LEVEL_BITS, offset, SHIFT)
    q, counts, factor = codebook(QUARTER, high-1)
    delta = F(1, PRECISION)
    one, false, floors = probability(bits, blocks, CURVATURE, delta, 3, counts, q, noise)
    net = 1-(1-one)**draws-ball(LOSS)-arb(2)**-35
    net -= draws*comb(blocks, 2)*arb(2)**-128
    assert net > arb('.5') and width*draws <= 2**28
    seed = 2*(LEVEL_BITS.bit_length()+SHIFT)
    random_bits = 2*START_BITS+seed+2*bits+32+128*blocks
    remaining = calendar(draws, width, random_bits)
    calls = draws*(blocks+1+bits)
    intervals = draws*(blocks+1+2*bits)
    cuts = LEVEL_BITS*(UNIT >> SHIFT)
    distinct = (LEVEL_BITS-24)*(UNIT >> SHIFT)
    assert calls == 768 and seed == 82 and factor == 78
    print('q low, q high, sign, first, last, codes, false',
          float(q), QUARTER/(high-1), factor, min(counts), max(counts), len(counts), float(false))
    print('two endpoints, net, calls, intervals, seconds per bit',
          *map(float, floors), float(net), calls, intervals, float(remaining/calls))
    print('cuts, distinct interior floor, ns per cut by bit and by interval',
          cuts, distinct, float(10**9*remaining/(calls*cuts)),
          float(10**9*remaining/(intervals*cuts)))
    return high-1, counts, factor, false


def reply(raw, quarter, factor, flag, scale):
    """Only the high bit is returned. A second value marks the allowed flip band."""
    residue = (factor*raw+flag*quarter) & (4*quarter-1)
    low = residue & (2*quarter-1)
    ambiguous = min(low, 2*quarter-low)*PRECISION <= factor*scale
    return int(residue >= 2*quarter), ambiguous


def quotient(raw, quarter, factor, flag, scale):
    """Independent exact reference, with inclusive tests for crossing a boundary."""
    numerator = factor*raw+flag*quarter
    left = (PRECISION*numerator-factor*scale-1)//(2*quarter*PRECISION)
    right = (PRECISION*numerator+factor*scale)//(2*quarter*PRECISION)
    return (numerator//(2*quarter)) % 2, left != right


def edges(low, counts, factor, false):
    """Integrate both actual production scales near all flag and orientation boundaries."""
    stats = Counter()
    for scale in (low, low+1):
        points = set()
        boundaries = {c: (-3, -1, 1, 3) for c in counts}
        boundaries[factor] = (-2, 0, 2)
        for c, jumps in boundaries.items():
            for k, side in product(jumps, (-1, 0, 1)):
                base = (PRECISION*k*QUARTER+side*scale*c)//(PRECISION*c)
                points.update((base-1, base, base+1))
        for raw in points:
            must = can = 0
            for c, mass in counts.items():
                bit, ambiguous = reply(raw, QUARTER, c, True, scale)
                assert (bit, ambiguous) == quotient(raw, QUARTER, c, True, scale)
                must += mass*(bit and not ambiguous)
                can += mass*(bit or ambiguous)
                stats['flag comparisons'] += 1
            assert can*scale**2*false.denominator <= GRID*false.numerator*raw**2
            sign, ambiguous = reply(raw, QUARTER, factor, False, scale)
            assert (sign, ambiguous) == quotient(raw, QUARTER, factor, False, scale)
            for orientation in (-1, 1):
                guaranteed = must if sign == (orientation < 0) and not ambiguous else 0
                error = PRECISION*(orientation*raw-scale)-scale
                denominator = (PRECISION*scale)**2
                assert guaranteed*denominator >= GRID*(denominator-CURVATURE*error**2)
                stats['oriented bounds'] += 1
            stats['ambiguous flags'] += int(can > must)
    print('42-bit edges', dict(stats))


def prefix_weights(bits, offset, table, rng, stats):
    """Return weights on exclusive divisor prefixes, plus an independent direct table."""
    size = 1 << (bits.bit_length()+SHIFT)
    a, b = rng.randrange(size), rng.randrange(size)
    constant = bits*UNIT+offset
    direct = []
    prefix = Counter()
    for e in range(bits):
        word = ((a*e+b) % size) >> bits.bit_length()
        base, cuts = octave(constant, SHIFT, word, table)
        base -= e*(UNIT >> SHIFT)
        left = 1 << e
        prefix[left] -= base
        prefix[2*left] += base-len(cuts)
        for h in cuts:
            first = left+(h*left+MANTISSA-1)//MANTISSA
            prefix[first] += 1
            stats['empty cuts'] += int(first == 2*left)
        for d in range(left, 2*left):
            power, h = coordinates(d)
            direct.append((constant-power*UNIT-fractional_code(h, table)+word) >> SHIFT)
    active = sorted((t, v) for t, v in prefix.items() if t > 1 and v)
    for d, value in enumerate(direct, 1):
        assert value == sum(v for t, v in active if d < t)
        stats['coefficient checks'] += 1
    return active, [0]+direct


def line(first, step, inverse, stats):
    """Each divisor gives either one clipped progression or no contribution."""
    terms = []
    for d in range(1, len(inverse)):
        if not inverse[d]:
            continue
        shared = gcd(step, d)
        if first % shared:
            stats['absent'] += 1
            continue
        period = d//shared
        start = -(first//shared)*pow(step//shared, -1, period) % period
        stats['reduced periods'] += int(period != d)
        terms.append((d, start, period, inverse[d]))
    return terms


def prefix_reply(terms, cuts, n, slope, offset, lo, hi, modulus):
    """One interval via signed Euclidean floor sums, then summation by parts."""
    running = 0
    total = 0
    position = 0
    for t, coefficient in cuts:
        while position < len(terms) and terms[position][0] < t:
            _, start, period, value = terms[position]
            count = signed_count(start, period, lo, hi, n, slope, offset)
            running = (running+value*count) % modulus
            position += 1
        total += coefficient*running
    return total % modulus


def select(n, priorities, read):
    """The selection layer sees one bit per call, including one bit per contrast."""
    flags = [i for i in range(len(priorities)) if read(i*n, (i+1)*n, True, False)]
    if not flags:
        return None
    group = min(flags, key=priorities.__getitem__)
    lo, hi = group*n, group*n+n
    sign = read(lo, hi, False, False)
    while lo+1 < hi:
        mid = (lo+hi)//2
        if read(lo, hi, False, True) == sign:
            hi = mid
        else:
            lo = mid
    return lo


def direct_selection(values, n, priorities, quarter, c, factor, scale, noisy):
    """Reference selection scans blocks in priority order and descends on exact vectors."""
    def check(value, flag=False):
        bit, ambiguous = quotient(value, quarter, c if flag else factor, flag, scale)
        return bit ^ int(noisy and ambiguous)

    for block in sorted(range(len(priorities)), key=priorities.__getitem__):
        start = n*block
        row = values[start:start+n]
        if not check(sum(row), True):
            continue
        sign = check(sum(row))
        while len(row) > 1:
            half = len(row)//2
            left, right = row[:half], row[half:]
            if check(sum(left)-sum(right)) == sign:
                row = left
            else:
                start += half
                row = right
        return start
    return None


def replay(offset, table):
    depth, bits, side = 6, 6, 16
    n, blocks, quarter = 8, 4, 1 << 16
    step, sites = progression(depth, 1, (side-1)*n*blocks+1)
    labels = [trial(t) for t in sites]
    assert all(proof(t, depth) == label for t, label in zip(sites, labels))
    stats = Counter(labels=len(sites))
    low = (bits*UNIT+offset) >> SHIFT
    _, counts, factor = codebook(quarter, low)
    rng = Random(2337)
    mu, _ = small_weights(1 << bits)
    inverse = reciprocal(step, (1 << bits)-1, 18)
    for x, y in product(range(side), repeat=2):
        cuts, weights = prefix_weights(bits, offset, table, rng, stats)
        scale = weights[1]
        assert scale in (low, low+1)
        stats['higher scale'] += int(scale > low)
        terms = line(sites[x], step*y, inverse, stats)
        slope, shift = rng.randrange(n), rng.randrange(n)
        draw = rng.getrandbits(32)
        for c, count in counts.items():
            if draw < count:
                break
            draw -= count
        priorities = [rng.getrandbits(128) for _ in range(blocks)]
        direct = []
        for i in range(n*blocks):
            j = x+y*i
            raw = sum(mu[d]*weights[d] for d in range(1, len(weights)) if sites[j] % d == 0)
            assert not labels[j] or raw == scale
            direct.append(raw if (slope*i+shift) % n < n//2 else -raw)

        def interval(lo, hi):
            exact = prefix_reply(terms, cuts, n, slope, shift, lo, hi, 4*quarter)
            assert exact == sum(direct[lo:hi]) % (4*quarter)
            stats['matched intervals'] += 1
            return exact

        def read(lo, hi, flag, contrast):
            multiplier = c if flag else factor
            mid = (lo+hi)//2
            if contrast:
                value = interval(lo, mid)-interval(mid, hi)
                reference = sum(direct[lo:mid])-sum(direct[mid:hi])
            else:
                value = interval(lo, hi)
                reference = sum(direct[lo:hi])
            bit, ambiguous = reply(value, quarter, multiplier, flag, scale)
            assert (bit, ambiguous) == quotient(reference, quarter, multiplier, flag, scale)
            lift = QUARTER//quarter
            assert (bit, ambiguous) == reply(value*lift, QUARTER, multiplier, flag, scale*lift)
            stats['bits'] += 1
            stats['deliberate flips'] += int(noisy and ambiguous)
            if flag:
                stats['unwrapped errors'] += int(bit != (abs(reference)*c >= quarter))
            return bit ^ int(noisy and ambiguous)

        selections = []
        for noisy in (False, True):
            choice = select(n, priorities, read)
            assert choice == direct_selection(direct, n, priorities, quarter, c, factor, scale, noisy)
            stats['matched selections'] += 1
            selections.append(choice)
            if choice is None:
                stats['empty'] += 1
                continue
            j = x+y*choice
            assert proof(sites[j], depth) == labels[j]
            stats['chosen proofs'] += 1
            stats['chosen primes'] += int(labels[j])
        stats['different outcomes'] += int(selections[0] != selections[1])
    assert 0 < stats['higher scale'] < side**2
    assert stats['unwrapped errors'] and stats['different outcomes'] and stats['deliberate flips']
    print('miniature', dict(stats))


if __name__ == '__main__':
    with ctx.workprec(200):
        gamma_code, log_table = lookup()
        plan = price(gamma_code)
    edges(*plan)
    replay(gamma_code, log_table)
