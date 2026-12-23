"""Bandwidth ceilings for listing the full contributing indices of folded prime panels."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import factorial, gcd, lcm
from time import perf_counter

from flint import arb, ctx

from prime_norm_prefix import H
from prime_norm_window_sampler import PRIMARY, REPLAY, SQUARE
from prime_norm_window_sampler_bulk import LEVEL_BITS, START_BITS
from prime_norm_window_sampler_fft import small_weights
from prime_norm_window_turns import trial

LIMIT = LEVEL_BITS-12
WHEEL_BITS = 26
BANDS = 8
GRID = 1000
SCALE = 10**8
DEPTH = 21
YEAR = 365*86400
RATE = 320_000_000_000


def down(value):
    return int(value.floor().unique_fmpz())


def up(value):
    return int(value.ceil().unique_fmpz())


def band_inputs():
    """Rounded lower prime masses and upper means of log_Z p in each band."""
    assert LIMIT % BANDS == 0
    ln2 = arb(2).log()

    def bounds(left, right):
        delta = 1/(2*(left*ln2)**2)
        width = (arb(right)/left).log()
        error = ((1+delta)/(1-delta)).log()+arb(2)**(-left)
        return down((width-error)*SCALE), up((width+error)*SCALE)

    bands = []
    for j in range(BANDS):
        left = max(WHEEL_BITS, j*LIMIT//BANDS)
        right = (j+1)*LIMIT//BANDS
        mass, _ = bounds(left, right)
        step = up((right-left+12/ln2)*GRID*SCALE/(LIMIT*mass))
        assert 0 < step < GRID and mass > 0
        bands.append((mass, step))
    _, small = bounds(WHEEL_BITS, LIMIT//2)
    _, large = bounds(LIMIT//2, LIMIT)
    print('prime bands, light and heavy upper numerators', bands, small, large)
    return bands, F(small, SCALE), F(large, SCALE)


def lower_moments(bands, small, large):
    """Mark one prime and charge repeated entries among the remaining factors."""
    current = [0]*GRID
    current[0] = 1
    lower = F(0)
    results = {}
    for k in range(DEPTH):
        ordered = sum(mass*max(0, (GRID-j)*LIMIT-GRID*(WHEEL_BITS+30))
                      for j, mass in enumerate(current))
        term = F(ordered, GRID*LIMIT*SCALE**k)
        if k >= 2:
            term -= F(k*(k-1), 2 << WHEEL_BITS)*(small+large)**(k-2)
        lower += term/factorial(k)
        results[k+1] = lower
        following = [0]*GRID
        for j, count in enumerate(current):
            if count:
                for mass, step in bands:
                    if j+step < GRID:
                        following[j+step] += count*mass
        current = following
    return results


def second_moment(small, large, r):
    """Common and private factors. Each index contains at most one heavy prime."""
    power = [small**j/factorial(j) for j in range(r+1)]
    prefix = [sum(power[:j+1]) for j in range(r+1)]
    result = F(0)
    for g in range(r+1):
        no_large = prefix[r-g]
        room = prefix[r-g-1] if g < r else 0
        result += power[g]*((no_large+large*room)**2+large*room**2)
    return result


def ceilings():
    ln2 = arb(2).log()
    assert LIMIT < LEVEL_BITS-7 and 2**24*sum(arb(1)/i for i in range(1, 129)) > 1+LEVEL_BITS*ln2
    assert 12/ln2+DEPTH*arb(2)**-WHEEL_BITS < 30
    assert 26+24+2*LIMIT-START_BITS < -170
    prime_upper = 1/(arb('.04')*(H-34)*ln2)+arb(2)**-180
    rho = F(up(prime_upper*10**15), 10**15)
    bands, small, large = band_inputs()
    lower = lower_moments(bands, small, large)
    costs = {}
    for r in range(9, DEPTH+1):
        # Round the first moment down. The single unit more than covers
        # the clipped interval and the variance bound's centering error.
        mean = int(lower[r])-1
        second = second_moment(small, large, r)
        relative = int(second/mean**2)+1
        assert mean > 0 and relative*mean**2 > second+F(1, 2**60)
        costs[r] = mean, relative
        print('cap, mean lower, variance coefficient upper', r, mean, relative)
    assert rho < F(109, 10**9)

    def panel(seconds, blocks, bits):
        width = 1 << bits
        accumulated = F(0)
        counts = Counter()
        for g in range(blocks):
            k = g*width
            best, choice = F(1), 0
            for r, (mean, relative) in costs.items():
                threshold = F(8*RATE*seconds, LIMIT*mean)
                if k > threshold:
                    chance = relative*k/(relative*k+(k-threshold)**2)
                    if chance < best:
                        best, choice = chance, r
            counts[choice] += 1
            accumulated += width*best
        bound = rho*accumulated
        return bound, counts

    budgets = (YEAR, int(290*86400-(PRIMARY+REPLAY)*SQUARE)+1, 3_116_248)
    for seconds in budgets:
        bound, caps = panel(seconds, 176, 15)
        print('seconds, one, union, fresh panels, caps',
              seconds, float(bound), float(4*bound), float(1-(1-bound)**4), dict(caps))
        assert 4*bound < F(1, 2)
    for blocks, bits, draws in ((240, 15, 4), (512, 15, 4), (832, 14, 3), (2304, 13, 4)):
        bound, _ = panel(YEAR, blocks, bits)
        print('full year, blocks, bits, draws, union, fresh',
              blocks, bits, draws, float(draws*bound), float(1-(1-bound)**draws))


def toy_moments():
    """Independently compare prime-marked, direct and common-factor expressions."""
    limit, cutoff = 4096, 8
    mu, _ = small_weights(limit)
    primes = [p for p in range(cutoff+1, limit+1) if trial(p)]
    logs = {p: arb(p).log()/arb(limit).log() for p in primes}
    light = sum((F(1, p) for p in primes if p*p <= limit), F(0))
    heavy = sum((F(1, p) for p in primes if p*p > limit), F(0))
    active = [d for d in range(1, limit+1) if mu[d] and gcd(d, 210) == 1]
    omega = {d: sum(d % p == 0 for p in primes) for d in active}
    for r in (1, 2, 3):
        marked = sum(sum(logs[p]/p for p in primes if t*p <= limit and t % p)/t
                     for t in active if omega[t] < r)
        indices = [d for d in active if 1 < d and omega[d] <= r]
        exact = sum(arb(d).log()/d for d in indices)/arb(limit).log()
        assert marked.overlaps(exact)
        # Count the unweighted upper moment using exact denominator multiplicities.
        pairs = Counter(lcm(a, b) for a in indices for b in indices)
        second = sum(F(m, d) for d, m in pairs.items())
        assert second < second_moment(light, heavy, r)
        print('miniature cap, indices, marked mean, unweighted pairs', r, len(indices),
              float(marked), len(indices)**2)


def toy_lines():
    """Use exact integer lengths and every start/slope, including short fibers."""
    step, origin, side, width, limit = 6, 1009, 32, 8, 192
    mu, _ = small_weights(limit)
    indices = [d for d in range(2, limit+1) if mu[d] and gcd(d, 210) == 1]
    mean = sum(F(d.bit_length(), d) for d in indices)
    tally = Counter()
    for d in indices:
        for e in indices:
            tally[lcm(d, e)] += d.bit_length()*e.bit_length()
    second = sum(F(mass, d) for d, mass in tally.items())
    cross = sum(F(d.bit_length()*e.bit_length(), d*e)
                for d in indices for e in indices if gcd(d, e) == 1)
    assert cross < mean**2
    weight = sum(d.bit_length() for d in indices)
    sites = [origin+step*t for t in range(width*(side-1)+1)]
    hits = [[d for d in indices if value % d == 0] for value in sites]
    load = [sum(d.bit_length() for d in row) for row in hits]
    primes = [trial(value) for value in sites]
    stats = Counter()
    for i in range(width):
        for t in range((i+1)*(side-1)+1):
            slopes = [y for y in range(side) if 0 <= t-i*y < side]
            if not slopes:
                continue
            positions = [j for j in range(width) if j != i]
            if not primes[t]:
                for y in slopes:
                    records = [d for j in positions for d in hits[t+(j-i)*y]]
                    stats['composite collisions'] += int(len(records) > len(set(records)))
                continue
            stats['prime fibers'] += 1
            stats['singleton fibers'] += int(len(slopes) == 1)
            columns = [[t+(j-i)*y for y in slopes] for j in positions]
            for row in columns:
                assert abs(sum(load[j] for j in row)-len(row)*mean) <= weight
                assert abs(sum(load[j]**2 for j in row)-len(row)*second) <= weight**2
                stats['first and second'] += 1
            for row, other in combinations(columns, 2):
                total = 0
                for a, b in zip(row, other):
                    assert all(gcd(d, e) == 1 for d in hits[a] for e in hits[b])
                    total += load[a]*load[b]
                    stats['coprime pairs'] += 1
                assert abs(total-len(row)*cross) <= weight**2
                stats['cross moments'] += 1
    assert stats['composite collisions'] and stats['singleton fibers']
    print('miniature lines', dict(stats))


if __name__ == '__main__':
    started = perf_counter()
    with ctx.workprec(180):
        ceilings()
        toy_moments()
        toy_lines()
    print('elapsed', round(perf_counter()-started, 4))
