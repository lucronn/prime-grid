"""Harmonic line sampling via cyclic integer prefix masses and exact toy controls."""

from collections import Counter
from fractions import Fraction as F
from itertools import accumulate, combinations_with_replacement
from math import gcd, isqrt, lcm
from random import Random
from time import perf_counter

from flint import arb, ctx

from prime_norm_prefix import H, LOSS
from prime_norm_window_sampler import calendar, prime_density
from prime_norm_window_sampler_fft import small_weights
from prime_norm_window_sampler_panels import progression
from prime_norm_window_turns import proof, trial

START_BITS = 219_000_000
LEVEL_BITS = 109_499_900
WHEEL_BITS = 20
PROB_BITS = 96


def energy_bound(level_bits):
    two = arb(2)
    logz = level_bits*two.log()
    wheel = two**WHEEL_BITS
    low, high = arb('.04'), arb('.041')
    logwheel = wheel.log()
    assert low*arb('1.782')*(logwheel+1/(2*logwheel)) < 1
    assert high*arb('1.781')*(logwheel-1/(2*logwheel)) > 1
    assert 110_730_949+3+2**21+START_BITS+26 < H-30
    assert H//2+30-START_BITS < -180
    assert high > low and prime_density(high) > two**-24
    extra = two**(26+24+2*level_bits-START_BITS)*(1+2*logz)
    assert extra < two**-122
    norm = (1+1/(wheel-1))**2*(1+1/wheel)*(1+two**-122)
    assert logwheel*(1+logwheel)+2 < 250
    assert 2**19+2 < level_bits
    assert two**(-90-24)*(2*(1+logz)**3).sqrt() < two**-74
    assert (two**24/(1+logz))*sum(two/(2*i) for i in range(1, 129)) > 1
    assert arb('.69')/logz-two**-32 > two**-28

    # V times the conditional second moment, using common V throughout.
    weighted = ((norm/logz).sqrt()+high.sqrt()*two**-74)**2
    weighted += high**2*(logz+251)/(4*2**48)
    return weighted


def physical():
    two = arb(2)
    low, high = arb('.04'), arb('.041')
    weighted = energy_bound(LEVEL_BITS)
    for width_bits, cap_bits in ((24, 4), (25, 5), (26, 6)):
        width = 2**width_bits
        mean = 1+(width-1)*weighted/low
        assert 2*mean < 2**cap_bits
        one = width*high*prime_density(high)/(high+(width-1)*weighted)
        net = 1-(1-one)**2-arb(LOSS.numerator)/LOSS.denominator-2*two**(cap_bits-128)
        assert (net > arb('.5')) == (width_bits >= 25)
        calls = 2*(width_bits+1)
        bits = 2*START_BITS+2*(LEVEL_BITS+PROB_BITS)+128
        remaining = calendar(2, width, bits)
        print('width bits, residue bits, mean cap, one, two net, calls, seconds per call',
              width_bits, 48+cap_bits, float(mean), float(one), float(net),
              calls, float(remaining/calls))


def liouville(level):
    """Recover the signs using the divisor-sum identity on squares."""
    signs = [int(isqrt(j)**2 == j) for j in range(level+1)]
    for d in range(1, level+1):
        assert abs(signs[d]) == 1
        for j in range(2*d, level+1, d):
            signs[j] -= signs[d]
    return signs


def weights(step, level):
    signs = liouville(level)
    harmonic = list(accumulate((F(1, j) for j in range(1, level+1)), initial=F(0)))
    return {d: signs[d]*harmonic[level//d]/harmonic[level]
            for d in range(1, level+1) if gcd(d, step) == 1}


def round_weights(exact, bits, level, seed, precision):
    """Use a shared random affine function. Toy probabilities are exact grid floors."""
    size = 1 << precision
    first, second = seed
    table = {}
    for d, value in exact.items():
        raw = value*(1 << bits)
        scaled = raw*size
        low = scaled.numerator//scaled.denominator
        base, offset = divmod(low, size)
        draw = ((first*d+second)//level) % size
        table[d] = base+int(draw < offset)
        assert 0 <= raw-F(low, size) < F(1, size)
    assert table[1] == 1 << bits
    return table


def merge(table, modulus):
    """Square the divisor expansion once for every prefix on the line."""
    active = [(d, a) for d, a in table.items() if a]
    merged = Counter()
    for (d, a), (e, b) in combinations_with_replacement(active, 2):
        merged[lcm(d, e)] += a*b*(1 if d == e else 2)
    return {k: c % modulus for k, c in merged.items() if c % modulus}


def progression_terms(first, step, merged, stats):
    terms = Counter()
    for k, coefficient in merged.items():
        shared = gcd(step, k)
        if shared > 1:
            stats['shared'] += 1
        if first % shared:
            stats['absent'] += 1
            continue
        period = k//shared
        start = -(first//shared)*pow(step//shared, -1, period) % period
        terms[start, period] += coefficient
    return terms


def pooled(terms, length, modulus):
    return sum(value*((length+period-1-start)//period)
               for (start, period), value in terms.items()) % modulus


def select(width, rank, read):
    left, right = 0, width
    while right-left > 1:
        middle = (left+right)//2
        if read(middle) >= rank:
            right = middle
        else:
            left = middle
    return left


def inspect(first, step, width, table, merged, bits, cap, flags, stats):
    unit = 1 << (2*bits)
    modulus = cap*unit
    terms = progression_terms(first, step, merged, stats)
    linear = [sum(c for d, c in table.items() if (first+i*step) % d == 0)
              for i in range(width)]
    raw = list(accumulate((a*a for a in linear), initial=0))
    reads = [pooled(terms, length, modulus) for length in range(width+1)]
    assert reads == [a % modulus for a in raw]
    floors = [a//unit for a in reads]
    direct = []
    for j in range(width):
        tickets = raw[j+1]//unit-raw[j]//unit
        if flags[j]:
            assert linear[j] == 1 << bits and tickets == 1
            stats['prime tickets'] += 1
        direct.extend([j]*tickets)
    recovered = [select(width, r, floors.__getitem__) for r in range(1, floors[-1]+1)]
    stats['prefixes'] += len(reads)
    stats['lines'] += 1
    stats['empty'] += int(not direct)
    stats['wrapped'] += int(len(direct) >= cap)
    if len(direct) < cap:
        assert direct == recovered
        stats['verified ranks'] += len(direct)
    else:
        stats['alias changes'] += int(direct[:len(recovered)] != recovered)
    return F(sum(flags[i] for i in recovered), len(recovered)) if recovered else F(0)


def check_gram(level, step, stats):
    """Reconstruct the coefficients without evaluating the line samples."""
    signs = liouville(level)
    mu, phi = small_weights(level)
    harmonic = sum(F(1, j) for j in range(1, level+1))
    for gap in (1, 5, 11, 13, 25, 55):
        m = step*gap
        table = weights(m, level)
        exact = F(0)
        for b in table:
            coefficient = sum(a/d for d, a in table.items() if d % b == 0)
            smooth = F(0)
            for t in range(1, level//b+1):
                off = t
                while gcd(off, m) != 1:
                    off //= gcd(off, m)
                if isqrt(off)**2 == off:
                    smooth += F(1, t)
            assert coefficient == signs[b]*smooth/(b*harmonic)
            exact += phi[b]*coefficient**2
            stats['coefficients'] += 1
            stats['square terms'] += int(not mu[b] and coefficient != 0)
        divisor = sum(a*c/lcm(d, e) for d, a in table.items() for e, c in table.items())
        assert divisor == exact
        stats['Gram checks'] += 1


def check_randomness(stats):
    level = 8
    size = 8
    for i, j in combinations_with_replacement(range(1, level+1), 2):
        if i == j:
            continue
        counts = Counter(((i*a+b)//level % size, (j*a+b)//level % size)
                         for a in range(level*size) for b in range(level*size))
        assert len(counts) == size**2 and set(counts.values()) == {level**2}
        stats['seed pairs'] += 1


def miniature(depth, side, width, level, rng, stats):
    bits = 5
    cap = 1 << ((width-1).bit_length()+1)
    step, sites = progression(depth, 1, width*(side-1)+1)
    labels = [trial(n) for n in sites]
    assert all(proof(n, depth) == flag for n, flag in zip(sites, labels))
    assert min(sites) > level
    stats['proofs'] += len(sites)
    check_gram(level, step, stats)
    exact = weights(step, level)
    start = perf_counter()
    seed = rng.randrange(level << PROB_BITS), rng.randrange(level << PROB_BITS)
    table = round_weights(exact, bits, level, seed, PROB_BITS)
    merged = merge(table, cap << (2*bits))
    prep = perf_counter()-start
    small = merge(table, 4 << (2*bits))
    mu, _ = small_weights(level)
    square_free = {k: a for k, a in table.items() if mu[k]}
    score = [sum(c for d, c in table.items() if n % d == 0) for n in sites]
    wrong = [sum(c for d, c in square_free.items() if n % d == 0) for n in sites]
    stats['omitting repeated powers'] += sum(a != b for a, b in zip(score, wrong))
    unsigned = [sum(abs(c) for d, c in table.items() if n % d == 0) for n in sites]
    stats['omitting signs'] += sum(a*a != b*b for a, b in zip(score, unsigned))
    exact_rate = F(0)
    baseline = F(0)
    for x in range(side):
        for slope in range(side):
            flags = [labels[x+i*slope] for i in range(width)]
            baseline += F(sum(flags), width)
            args = sites[x], step*slope, width, table
            exact_rate += inspect(*args, merged, bits, cap, flags, stats)
            inspect(*args, small, bits, 4, flags, stats)
    print('depth, K, N, z, orders, merged, prep ms', depth, side, width, level,
          len(table), len(merged), round(1000*prep, 3))
    print('uniform, ticket', float(baseline/side**2), float(exact_rate/side**2))


if __name__ == '__main__':
    with ctx.workprec(200):
        physical()
    totals = Counter()
    check_randomness(totals)
    generator = Random(20261220)
    for settings in ((4, 4, 8, 16), (5, 8, 16, 32), (6, 16, 32, 64), (7, 8, 64, 128)):
        miniature(*settings, generator, totals)
    assert all(totals[k] for k in ('shared', 'absent', 'empty', 'wrapped', 'alias changes',
                                   'square terms', 'omitting repeated powers', 'omitting signs',
                                   'prime tickets'))
    print(dict(totals))
