"""One high bit of a signed progression sum, with exact ambiguous-edge controls."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import ceil, comb
from random import Random
from time import perf_counter

from flint import arb, ctx

from prime_norm_prefix import LOSS
from prime_norm_window_sampler import calendar, prime_density
from prime_norm_window_sampler_bulk import (
    LEVEL_BITS, PROB_BITS, START_BITS, energy_bound, progression_terms,
    round_weights, weights,
)
from prime_norm_window_sampler_panels import progression
from prime_norm_window_turns import proof, trial
from quadratic_line_radius_strip_singular_bridge import floor_sum

R = 1 << 24
GRID = 1 << 32


def law(q, curvature):
    """Masses of ceil(q/t) for CDF (1-A(1-t)^2)_+, rounding the CDF up."""
    counts = {}
    tail = GRID
    for c in range(int(q)+1, ceil(2*q)+1):
        remaining = max(0, ceil(GRID*(1-curvature*(1-F(q, c))**2)))
        if remaining < tail:
            counts[c] = tail-remaining
        tail = remaining
    assert tail == 0 and sum(counts.values()) == GRID
    return counts


def false_constant(counts, q, delta):
    """Supremum of P(tau <= x+delta)/x^2 at the threshold jumps."""
    mass = 0
    best = F(0)
    for c in sorted(counts, reverse=True):
        mass += counts[c]
        best = max(best, F(mass, GRID)/(F(q, c)-delta)**2)
    return best


def ball(x):
    return arb(x.numerator)/x.denominator


def probability(bits, blocks, curvature, delta, k, counts, q, noise):
    n, width = 1 << bits, blocks << bits
    assert width <= 2**26
    # Ensure the entire guaranteed root window stays below the upper edge.
    radius = 1/ball(curvature).sqrt()
    assert 1+radius+2*ball(delta) < min(arb(2), ball(3*q)/max(counts))
    assert 1-radius > 0
    false = false_constant(counts, q, delta)
    floors = []
    for density in (arb('.04'), arb('.041')):
        cost = noise/density
        keep = 1-ball(curvature)*((n-1)*cost+ball(delta)**2)
        keep -= (2*n-2-bits)*cost/(1-ball(delta))**2
        rivals = ball(false)*(width-n)*cost
        chance = (2*k*keep-rivals)/(k*(k+1))
        floors.append(width*prime_density(density)*chance)
        assert 0 < chance < keep < 1
    return floors[0].min(floors[1]), false, floors


def price(draws, bits, blocks, curvature, denominator, k, fixed=False):
    width = blocks << bits
    q = 4 if fixed else 64
    counts = {5: GRID} if fixed else law(q, curvature)
    if fixed:
        assert F(curvature)*(1-F(q, 5))**2 == 1
    lower, false, floors = probability(bits, blocks, curvature, F(1, denominator), k,
                                       counts, q, energy_bound(LEVEL_BITS))
    net = 1-(1-lower)**draws-ball(LOSS)-draws*comb(blocks, 2)*arb(2)**-128
    calls = draws*(blocks+1+bits)
    seeds = 2*START_BITS+2*(LEVEL_BITS+PROB_BITS)+2*bits+128*blocks
    if not fixed:
        seeds += 32
    seconds = calendar(draws, width, seeds)
    print('plan, codes, false, endpoints, net, calls, s/call',
          (draws, bits, blocks, curvature, denominator, k, q), len(counts),
          float(false), *map(float, floors), float(net), calls, float(seconds/calls))
    return net


def signed_count(start, period, lo, hi, n, slope, offset):
    """Count the signed contributions of one residue in a clipped interval."""
    first = lo+(start-lo) % period
    if first >= hi:
        return 0
    size = 1+(hi-1-first)//period
    step = slope*period % n
    init = (slope*first+offset) % n
    upper = floor_sum(size, n, step, init+n//2)
    lower = floor_sum(size, n, step, init)
    return size-2*(upper-lower)


def sign(i, n, slope, offset):
    return 1 if (slope*i+offset) % n < n//2 else -1


def bit(raw, q, multiplier, flag):
    """Read one bit and the exact distance numerator to the nearest allowed flip."""
    quarter = q*R
    residue = (raw*multiplier+quarter*flag) % (4*quarter)
    tail = residue % (2*quarter)
    return int(residue >= 2*quarter), min(tail, 2*quarter-tail)


def possible(raw, q, multiplier, flag, error):
    answer, distance = bit(raw, q, multiplier, flag)
    if distance <= error*multiplier:
        return {0, 1}
    return {answer}


def mask_tests(stats):
    for n in (2, 4, 8, 16):
        rows = [[sign(i, n, a, b) for i in range(n)]
                for a, b in product(range(n), repeat=2)]
        for i, j in product(range(n), repeat=2):
            assert sum(row[i]*row[j] for row in rows) == n*n*(i == j)
            stats['orthogonality'] += 1
        if n >= 4:
            # Removing all even slopes creates an antipodal correlation.
            assert all(sign(n//2, n, a, 0) == -1 for a in range(1, n, 2))
        for a, b in product(range(n), repeat=2):
            for period in (1, 2, 3, 5, n+1):
                for lo, hi in ((0, n), (n//2, n), (1, n-1), (n, n)):
                    start = (3*a+b) % period
                    actual = signed_count(start, period, lo, hi, n, a, b)
                    expected = sum(sign(i, n, a, b) for i in range(lo, hi)
                                   if i % period == start)
                    assert actual == expected
                    stats['clipped signs'] += 1


def edge_tests(stats):
    """Integrate the actual finite law at both edges, including exact ties and wraps."""
    for q, curvature, counts in ((64, 6, law(64, 6)), (64, 9, law(64, 9)),
                                 (4, 25, {5: GRID})):
        error = R//128
        false = false_constant(counts, q, F(error, R))
        points = set(range(-4*R, 4*R+1, R//64))
        for c in counts:
            for m in (-3, -1, 1, 3):
                base = (m*R*q)//c
                points.update(base+shift+offset for shift in (-error, 0, error)
                              for offset in (-1, 0, 1))
        for raw in points:
            can = must = 0
            for c, count in counts.items():
                outcomes = possible(raw, q, c, True, error)
                can += count*(1 in outcomes)
                must += count*(outcomes == {1})
                # Independent quotient formula with signed inputs and floors.
                answer = bit(raw, q, c, True)[0]
                assert answer == ((raw*c+q*R)//(2*q*R)) % 2
                stats['edge bits'] += 1
            assert F(can, GRID) <= false*F(raw, R)**2
            for orientation in (-1, 1):
                wanted = int(orientation < 0)
                oriented = possible(raw, q, q, False, error) == {wanted}
                target = 1-curvature*F(orientation*raw-R-error, R)**2
                assert oriented*F(must, GRID) >= target
                stats['guaranteed directions'] += 1
            stats['ambiguous edge cases'] += int(must < can)


def reachable(values, n, q, error):
    """Follow all admissible sign replies for one selected block."""
    positions = set()
    for polarity in possible(sum(values), q, q, False, error):
        stack = [(0, n)]
        while stack:
            lo, hi = stack.pop()
            if hi-lo == 1:
                positions.add(lo)
                continue
            mid = (lo+hi)//2
            diff = sum(values[lo:mid])-sum(values[mid:hi])
            directions = possible(diff, q, q, False, error)
            if polarity in directions:
                stack.append((lo, mid))
            if 1-polarity in directions:
                stack.append((mid, hi))
    return positions


def synthetic(stats):
    """Adversarial flags and branch paths integrated over the shared multiplier law."""
    n, q, error = 4, 64, R//128
    counts = law(q, 6)
    false = false_constant(counts, q, F(error, R))
    # The first score is a planted prime. Include near cancellation and large aliases.
    for tail in product((-R//8, 0, R//8, R), repeat=n-1):
        for other in ((0, R//8, -R//4, 0), (R, R, R, R), (0, 0, 0, 0)):
            guaranteed = 0
            for a, b in product(range(n), repeat=2):
                row = [sign(j, n, a, b) for j in range(n)]
                left = [x*s for x, s in zip((R,)+tail, row)]
                right = sum(x*s for x, s in zip(other, row))
                if reachable(left, n, q, error) != {0}:
                    continue
                for c, mass in counts.items():
                    if possible(sum(left), q, c, True, error) == {1}:
                        rival = 1 in possible(right, q, c, True, error)
                        guaranteed += mass*(2-int(rival))
            actual = F(guaranteed, 2*GRID*n*n)
            keep = 1-6*F(sum(x*x for x in tail)+error**2, R*R)
            keep -= F(sum(x*x for x in tail)+tail[0]**2, (R-error)**2)
            competitor = false*F(sum(x*x for x in other), R*R)
            assert actual >= keep-competitor/2
            stats['adversarial panels'] += 1
            stats['positive lower bounds'] += int(keep > competitor/2)


def replay(stats):
    depth, level, side = 6, 32, 16
    n, blocks, q, error = 8, 4, 64, R//128
    step, sites = progression(depth, 1, (side-1)*blocks*n+1)
    labels = [trial(t) for t in sites]
    assert all(proof(t, depth) == label for t, label in zip(sites, labels))
    stats['labels'] += len(sites)
    rng = Random(5701)
    exact = weights(step, level)
    counts = law(q, 6)
    for x, y in product(range(side), repeat=2):
        seed = rng.randrange(level << PROB_BITS), rng.randrange(level << PROB_BITS)
        table = round_weights(exact, 24, level, seed, PROB_BITS)
        terms = progression_terms(sites[x], step*y, table, stats)
        slope, offset = rng.randrange(n), rng.randrange(n)
        draw = rng.getrandbits(32)
        for c, mass in counts.items():
            if draw < mass:
                break
            draw -= mass
        priorities = [rng.getrandbits(128) for _ in range(blocks)]
        direct = []
        for i in range(blocks*n):
            j = x+y*i
            score = sum(v for d, v in table.items() if sites[j] % d == 0)
            assert not labels[j] or score == R
            direct.append(score*sign(i, n, slope, offset))

        def total(lo, hi):
            raw = sum(weight*signed_count(start, period, lo, hi, n, slope, offset)
                      for (start, period), weight in terms.items())
            assert raw == sum(direct[lo:hi])
            stats['floor replies'] += 1
            return raw

        def read(raw, flag, adversarial):
            factor = c if flag else q
            answer, distance = bit(raw, q, factor, flag)
            if adversarial and distance <= error*factor:
                stats['flips'] += 1
                return 1-answer
            return answer

        def select(adversarial):
            flags = [g for g in range(blocks)
                     if read(total(g*n, (g+1)*n), True, adversarial)]
            if not flags:
                return None
            g = min(flags, key=priorities.__getitem__)
            lo, hi = g*n, (g+1)*n
            polarity = read(total(lo, hi), False, adversarial)
            while hi-lo > 1:
                mid = (lo+hi)//2
                direction = read(total(lo, mid)-total(mid, hi), False, adversarial)
                if direction == polarity:
                    hi = mid
                else:
                    lo = mid
            return lo

        chosen = select(False)
        noisy = select(True)
        stats['changed outcomes'] += int(chosen != noisy)
        stats['panels'] += 1
        for g in range(blocks):
            raw = sum(direct[g*n:(g+1)*n])
            stats['wrong unwrapped flags'] += int((abs(raw)*c >= q*R) != bit(raw, q, c, True)[0])
        if noisy is None:
            stats['empty'] += 1
        else:
            j = x+y*noisy
            assert proof(sites[j], depth) == labels[j]
            stats['selected primes'] += labels[j]
        assert chosen is None or chosen in range(n*blocks)
    assert stats['flips'] and stats['changed outcomes'] and stats['wrong unwrapped flags']


if __name__ == '__main__':
    with ctx.workprec(200):
        for args in ((4, 15, 176, 6, 128, 3), (4, 15, 192, 6, 64, 3),
                     (4, 15, 240, F(25, 4), 32, 4), (4, 15, 512, F(25, 4), 16, 9),
                     (3, 14, 832, 9, 128, 6), (4, 13, 2304, 25, 128, 11, True)):
            net = price(*args)
            assert (net > arb('.5')) == (args[2] != 192)
    clock = perf_counter()
    stats = Counter()
    mask_tests(stats)
    edge_tests(stats)
    synthetic(stats)
    replay(stats)
    print('controls', dict(stats), 's', round(perf_counter()-clock, 4))
