"""Dirichlet inversion and digital sections for finite signed harmonic block sums."""

from collections import Counter
from fractions import Fraction as F
from itertools import accumulate
from math import gcd
from random import Random
from time import perf_counter

from flint import arb, ctx, fmpz_poly

from prime_norm_window_sampler_blocks import centered, choose
from prime_norm_window_sampler_bulk import (
    LEVEL_BITS, PROB_BITS, START_BITS, round_weights,
)
from prime_norm_window_sampler_chips import digital, offsets
from prime_norm_window_sampler_fft import small_weights
from prime_norm_window_sampler_panels import progression
from prime_norm_window_turns import proof, trial


def product(first, second, modulus):
    """Dirichlet multiplication of finite coefficient vectors, truncating by product."""
    level = len(first)-1
    result = [0]*(level+1)
    for i in range(1, level+1):
        if first[i]:
            for j in range(1, 1+level//i):
                result[i*j] += first[i]*second[j]
    return [v % modulus for v in result]


def reciprocal(step, level, precision):
    """Balanced truncated geometric inverse and the independent weak-tuple power."""
    unit = [0, 1]+[0]*(level-1)
    modulus = 1 << precision
    base = [0]+[int(gcd(d, step) == 1) for d in range(1, level+1)]
    tail = base.copy()
    tail[1] = 0
    result = [(a-b) % modulus for a, b in zip(unit, tail)]
    for _ in range(5):
        tail = product(tail, tail, modulus)
        term = tail.copy()
        term[1] += 1
        result = product(result, term, modulus)
    weak = base
    inverse = unit
    # This toy exponent bound is valid even without the wheel.
    extra = (level.bit_length()-1).bit_length()-1
    for _ in range(precision+extra):
        inverse = product(inverse, weak, modulus)
        weak = product(weak, weak, modulus)
    assert weak == unit and product(inverse, base, modulus) == unit
    assert inverse == result
    return result


def coefficients(step, level, bits, precision, rng):
    """Round positive magnitudes, then apply the reciprocal in the reply ring."""
    mu, _ = small_weights(level)
    inv = reciprocal(step, level, precision)
    mod = 1 << precision
    harmonic = list(accumulate((F(1, k) for k in range(1, level+1)), initial=F(0)))
    sizes = {d: harmonic[level//d]/harmonic[level] for d in range(1, level+1)
             if gcd(d, step) == 1}
    seed = (rng.randrange(level << PROB_BITS), rng.randrange(level << PROB_BITS))
    rounded = round_weights(sizes, bits, level, seed, PROB_BITS)
    reference = {d: mu[d]*a for d, a in rounded.items() if mu[d]*a}
    result = {d: inv[d]*a % mod for d, a in rounded.items() if inv[d]*a % mod}
    assert result == {d: a % mod for d, a in reference.items()}
    return result, reference


def gram(step, level, stats):
    mu, phi = small_weights(level)
    harmonic = list(accumulate((F(1, j) for j in range(1, level+1)), initial=F(0)))
    for gap in (1, 5, 11, 13, 17, 35):
        m = step*gap
        table = {d: mu[d]*harmonic[level//d] for d in range(1, level+1) if gcd(d, m) == 1}
        counted = energy = 0
        for b in table:
            direct = sum(v/d for d, v in table.items() if d % b == 0)
            inside = F(0)
            for t in range(1, level//b+1):
                off = t
                while gcd(off, m*b) > 1:
                    off //= gcd(off, m*b)
                if off == 1:
                    inside += F(1, t)
            assert direct == mu[b]*inside/b
            counted += mu[b]**2*inside/b
            energy += phi[b]*direct**2
            stats['frequencies'] += 1
        assert counted == harmonic[level]
        assert energy == sum(v*w*gcd(d, e)/(d*e)
                             for d, v in table.items() for e, w in table.items())
        stats['norms'] += 1


def phase_row(bits, rng):
    precision = 2*bits
    size = 1 << precision
    gamma, u, v = (rng.randrange(size) for _ in range(3))
    extra = [rng.choice(options) for options in offsets(bits, precision, 'short')]
    axes = ((1, 0), (0, 1), (-1, 0), (0, -1))
    return [axes[((gamma+u*i+v*i*i+digital(i, extra)) % size)*4//size]
            for i in range(1 << bits)]


def reduce_poly(poly, modulus):
    return fmpz_poly([int(x) % modulus for x in poly.coeffs()])


def separate(poly, bit, modulus):
    return fmpz_poly([int(x) % modulus for x in poly.coeffs()[bit::2]])


def rational(origin, step, slope, pattern, positions, table, modulus):
    """Form two generating functions in the start, with a common odd-period denominator."""
    num = [fmpz_poly(), fmpz_poly()]
    denom = fmpz_poly([1])
    for d, weight in table.items():
        powers = [[0]*d for _ in range(2)]
        start = -origin*pow(step, -1, d) % d
        for i in positions:
            residue = (start-slope*i) % d
            for axis in (0, 1):
                powers[axis][residue] += weight*pattern[i][axis]
        factor = fmpz_poly([1]+[0]*(d-1)+[-1])
        for axis in (0, 1):
            num[axis] = reduce_poly(num[axis]*factor+denom*fmpz_poly(powers[axis]), modulus)
        denom *= factor
    opposite = fmpz_poly([(-1)**i*v for i, v in enumerate(denom.coeffs())])
    assert separate(denom*opposite, 0, modulus) == reduce_poly(denom, modulus)
    assert separate(denom*opposite, 1, modulus) == fmpz_poly()
    return num, opposite


def value(num, opposite, start, modulus):
    """Repeated even/odd section. Only the numerator changes."""
    while start:
        num = separate(num*opposite, start & 1, modulus)
        start >>= 1
    return int(num[0]) % modulus


def miniature(depth, bits, level, rng, stats):
    width = 1 << bits
    side = 8
    step, sites = progression(depth, 1, (side-1)*width+1)
    assert sites[0] > level
    prime = [trial(n) for n in sites]
    assert all(proof(n, depth) == flag for n, flag in zip(sites, prime))
    stats['labels'] += len(sites)
    gram(step, level, stats)
    precision = 39
    modulus = 1 << precision
    time = perf_counter()
    table, signed = coefficients(step, level, 24, precision, rng)
    preparation = perf_counter()-time
    samples = [sum(c for d, c in signed.items() if n % d == 0) for n in sites]
    assert all(a == 1 << 24 for a, flag in zip(samples, prime) if flag)
    pattern = phase_row(bits, rng)
    visits = 0
    time = perf_counter()
    for slope in (0, 1, 5, 7):
        roots = {}
        for stride in (1, 2, 4):
            for residue in range(stride):
                indices = range(residue, width, stride)
                num, opposite = rational(sites[0], step, slope, pattern, indices, table, modulus)
                for x in range(side):
                    expected = tuple(sum(samples[x+i*slope]*pattern[i][axis] for i in indices)
                                     % modulus for axis in (0, 1))
                    output = tuple(value(v, opposite, x, modulus) for v in num)
                    assert output == expected
                    roots[x, residue, stride] = output
                    stats['node replies'] += 1
                    stats['short aliases'] += int(any(centered(v, 22) != centered(v, precision)
                                                      for v in output))
                    visits += 1
        for x in range(side):
            for stride in (1, 2):
                for r in range(stride):
                    father = roots[x, r, stride]
                    first = roots[x, r, 2*stride]
                    second = roots[x, r+stride, 2*stride]
                    assert second == tuple((a-b) % modulus for a, b in zip(father, first))
                    stats['subtractions'] += 1
    print('depth, slots, level, orders, denominator degree, replies, setup/read ms',
          depth, width, level, len(table), sum(table), visits,
          round(preparation*1e3, 3), round((perf_counter()-time)*1e3, 3))


def sample_panels():
    """Check a full root choice and parity-first descent against direct integer scores."""
    depth, bits, level = 6, 3, 32
    side, width, precision = 8, 1 << bits, 38
    modulus = 1 << precision
    step, sites = progression(depth, 1, (side-1)*2*width+1)
    labels = [trial(n) for n in sites]
    rng = Random(39019)
    stats = Counter()
    for x in range(side):
        for slope in range(side):
            table, signed = coefficients(step, level, 24, precision, rng)
            phases = phase_row(bits, rng) + phase_row(bits, rng)
            indices = [x+i*slope for i in range(2*width)]
            scores = [sum(c for d, c in signed.items() if sites[k] % d == 0)
                      for k in indices]
            stats['prime slots'] += sum(labels[k] for k in indices)
            assert all(a == 1 << 24 for a, k in zip(scores, indices) if labels[k])

            def direct(positions):
                return tuple(sum(scores[i]*phases[i][axis] for i in positions)
                             for axis in (0, 1))

            def read(positions):
                num, opposite = rational(sites[0], step, slope, phases, positions,
                                         table, modulus)
                reply = tuple(centered(value(v, opposite, x, modulus), precision) for v in num)
                assert reply == direct(positions)
                stats['calls'] += 1
                return reply

            blocks = [range(width), range(width, 2*width)]
            roots = [read(block) for block in blocks]
            chosen = choose(roots, rng)
            if chosen is None:
                stats['zero panels'] += 1
                continue
            node, parent = blocks[chosen], roots[chosen]
            while len(node) > 1:
                left = read(node[::2])
                right = tuple(centered(a-b, precision) for a, b in zip(parent, left))
                assert right == direct(node[1::2])
                stats['subtractions'] += 1
                branch = choose([left, right], rng)
                assert branch is not None
                node, parent = node[branch::2], (left, right)[branch]
            position = node[0]
            k = indices[position]
            assert scores[position] and parent == direct(node)
            assert proof(sites[k], depth) == labels[k]
            stats['draws'] += 1
            stats['prime draws'] += labels[k]
    assert stats['draws'] + stats['zero panels'] == side**2
    print('integrated panels', dict(stats))


def physical():
    two = arb(2)
    w = 2**20
    # Inverse degree 43 is sufficient with excess at most two.
    assert 44-(44).bit_count() == 41
    assert 43-(43).bit_count() == 39
    a = arb(48)/210
    debit = two**28*(a/3+a*a/2+a**3/6)/(w-210)**3+two**-500
    assert debit < two**-35
    print('repeat excess debit', float(debit))
    for level in (57_000_000, LEVEL_BITS):
        assert level//20 < 2**23
        assert 61-22 >= 39
        assert 28+level-START_BITS < -500
        # Isolated prime frequencies. A geometric series survives mod two.
        logz = level*two.log()
        primes = arb('.69')/(128*logz)-5/(w*(logz-w.bit_length()*two.log()))
        assert primes > two**-34
        assert two**24*sum(arb(1)/i for i in range(1, 129))/(1+logz) > 1
        assert two**24*(1+20*two.log())/logz < 8
        assert START_BITS//(level-20) <= 4
        rank_bits = min(START_BITS-2*level, 2*level-56)
        assert rank_bits >= 200
        print('level, scalar rank bits, dyadic cut rank bits', level, 2*level-56, rank_bits)


if __name__ == '__main__':
    with ctx.workprec(200):
        physical()
    stats = Counter()
    rng = Random(2919)
    for case in ((4, 3, 8), (5, 4, 16), (6, 5, 32), (7, 6, 64)):
        miniature(*case, rng, stats)
    print('checks', dict(stats))
    sample_panels()
