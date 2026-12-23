"""Exact worst-case signed prefix comparisons with one dyadic draw per panel."""

from collections import Counter
from fractions import Fraction
from itertools import accumulate, product

from flint import ctx

from prime_norm_window_sampler_panels import progression, scores
from prime_norm_window_turns import proof, trial


def ceil_div(a, b):
    return -(-a//b)


def draw_counts(prefix, prime, grid, tolerance, cap):
    """Return exact-positive and adversarial hits in common integer mass units."""
    total = prefix[-1]
    if not total:
        assert not any(prime)
        return 0, 0
    # A leaf can be reached iff all of its ancestral answers are allowed.
    # The strongest left and right constraints are the cuts at its endpoints.
    ideal = 0
    rejected = 0
    end = 0
    for i, positive in enumerate(prime):
        a, b = prefix[i:i+2]
        if positive:
            ideal += ceil_div(grid*b, total)-ceil_div(grid*a, total)
        else:
            # Union the closed intervals that can reach a composite.
            start = max(end, ceil_div(grid*(a-tolerance), total))
            stop = min(grid, grid*(b+tolerance)//total+1)
            rejected += max(0, stop-start)
            end = stop
    worst = grid-rejected if total <= cap else grid*int(all(prime))
    assert 0 <= worst <= ideal <= grid
    return ideal, worst


def enumerate_signs(prefix, prime, grid, tolerance, cap, stats):
    """Enumerate every legal vector of cut signs, including inconsistent ones."""
    total = prefix[-1]
    ideal = worst = 0
    for r in range(grid):
        options = []
        for value in prefix[1:-1]:
            diff = grid*value-r*total
            if total > cap or abs(diff) <= grid*tolerance:
                options.append((False, True))
                if total <= cap:
                    stats['touching'] += int(abs(diff) == grid*tolerance)
                    stats['exact ties'] += int(diff == 0)
            else:
                options.append((diff > 0,))
        possible_miss = False
        for signs in product(*options):
            stats['vectors'] += 1
            stats['nonmonotone'] += int(any(a > b for a, b in zip(signs, signs[1:])))
            lo, hi = 0, len(prime)
            while hi-lo > 1:
                mid = (lo+hi)//2
                if signs[mid-1]:
                    hi = mid
                else:
                    lo = mid
            possible_miss |= not prime[lo]
        worst += int(not possible_miss)
        if total:
            chosen = next(i for i, v in enumerate(prefix[1:]) if grid*v > r*total)
            ideal += prime[chosen]
    return ideal, worst


def synthetic():
    stats = Counter()
    # One unit weighs four. A composite can have exactly the prime score.
    alphabet = ((0, False), (1, False), (4, False), (4, True), (6, False))
    for width in (4, 5):
        for entries in product(alphabet, repeat=width):
            weights, prime = zip(*entries)
            prefix = list(accumulate(weights, initial=0))
            # Stress both equalities at error 1/4 and an overflow at mass >4.
            args = prefix, prime, 16, 1, 16
            hits = draw_counts(*args)
            assert hits == enumerate_signs(*args, stats)
            stats['arrays'] += 1
            stats['overflow'] += int(prefix[-1] > 16)
            stats['adversarial loss'] += int(hits[0] > hits[1])
    assert all(stats[key] for key in ('nonmonotone', 'touching', 'exact ties',
                                      'overflow', 'adversarial loss'))
    print('synthetic', dict(stats))


def prime_runs(prefix, prime, grid, tolerance):
    """Independent count from strict intervals for maximal runs of primes."""
    total = prefix[-1]
    hits = 0
    i = 0
    while i < len(prime):
        if not prime[i]:
            i += 1
            continue
        j = i+1
        while j < len(prime) and prime[j]:
            j += 1
        start = 0 if not i else grid*(prefix[i]+tolerance)//total+1
        stop = grid if j == len(prime) else ceil_div(grid*(prefix[j]-tolerance), total)
        hits += max(0, stop-start)
        i = j
    return hits


def replay(depth, extra, size, level, width, stats):
    step, values = progression(depth, extra, size)
    _, peak, score = scores(step, values, level)
    prime = [trial(n) for n in values]
    for n, f, positive in zip(values, score, prime):
        assert proof(n, depth) == positive
        assert not positive or f == peak
        stats['proof pass' if positive else 'proof reject'] += 1
    # Use a common denominator so all 65,536 ranks and both error edges are exact.
    grid = 2**16
    unit = 64*peak**2
    tolerance = peak**2
    masses = [64*f*f for f in score]
    continuous, threshold = Counter(), Counter()
    total_primes = conditional = ideal = worst = 0
    for x in range(size):
        for y in range(size):
            indices = [(x+i*y) % size for i in range(width)]
            prefix = list(accumulate((masses[h] for h in indices), initial=0))
            flags = [prime[h] for h in indices]
            count = sum(flags)
            total = prefix[-1]
            assert total <= 27*unit
            exact, guaranteed = draw_counts(prefix, flags, grid, tolerance, 27*unit)
            assert guaranteed == prime_runs(prefix, flags, grid, tolerance)
            assert guaranteed*total >= count*(grid*(unit-2*tolerance)-total)
            stats['panels'] += 1
            stats['duplicates'] += int(len(set(indices)) < width)
            stats['zero mass'] += int(total == 0)
            stats['loss panels'] += int(guaranteed < exact)
            if count:
                continuous[total] += count*unit
                marks = sum(score[h] >= peak for h in indices)
                threshold[marks] += count
            total_primes += count
            conditional += count*total
            ideal += exact
            worst += guaranteed
    expected = Fraction(total_primes, size**2)
    mean = Fraction(conditional, total_primes*unit)
    assert expected == Fraction(width*sum(prime), size) and 2*mean <= 27
    bound = expected*(Fraction(31, 32)/mean-Fraction(1, grid))
    law = sum(Fraction(a, t) for t, a in continuous.items())/size**2
    bit = sum(Fraction(a, t) for t, a in threshold.items())/size**2
    direct = Fraction(ideal, grid*size**2)
    robust = Fraction(worst, grid*size**2)
    assert 0 < bound <= robust <= direct <= 1
    assert abs(direct-law) <= expected/grid
    assert expected/mean <= law <= 1 and 0 < bit <= 1
    print('depth, extra, size, level, width', (depth, extra, size, level, width),
          'continuous, dyadic, worst, lower, threshold',
          *(f'{float(x):.10f}' for x in (law, direct, robust, bound, bit)))
    return values


def physical():
    """Rational enclosures, independent of the sampler calendar implementation."""
    # log(2) = 2 atanh(1/3). Bound the remaining positive terms geometrically.
    low = 2*sum(Fraction(1, (2*j+1)*3**(2*j+1)) for j in range(20))
    high = low+Fraction(9, 4*41*3**41)
    level = 110_730_880
    bits = 221_461_850
    width = 2**28
    wheel = Fraction(2, 7)
    eps = (1+2*level*high)/2**(bits-2*level-27)
    assert eps < Fraction(1, 2**35)
    density = 1/(wheel*332_192_840*high)-Fraction(1, 2**180)
    mean = 1+(width-1)*(1+eps)/(wheel*level*low)
    # The tangent (2*mean-T)/mean² is nonpositive above the arbitrary-answer cap.
    assert 2*mean < 27
    chance = width*density*(Fraction(31, 32)/mean-Fraction(1, 2**16))
    net = 1-(1-chance)**2-Fraction('.002002')-Fraction(1, 2**60)
    assert net > Fraction('.50584864')
    calls = 2*28
    packed = 2*(2*bits+16)//8
    squares = 2*652_514_127+664_385_680
    remaining = 290*86400-10920-Fraction(width*2, 1000)-squares*Fraction('.0066899224')
    print('physical mean, one, two net', *map(float, (mean, chance, net)))
    print('calls, packed bytes, remaining seconds, seconds/call',
          calls, packed, float(remaining), float(remaining/calls))


if __name__ == '__main__':
    synthetic()
    totals = Counter()
    seen = set()
    with ctx.workprec(150):
        for parameters in ((4, 1, 32, 5, 4), (5, 1, 128, 13, 8),
                           (5, 5, 64, 29, 8), (6, 1, 128, 65, 8)):
            labels = replay(*parameters, totals)
            assert seen.isdisjoint(labels)
            seen.update(labels)
    print('distinct labels', len(seen), 'cyclic', dict(totals))
    physical()
