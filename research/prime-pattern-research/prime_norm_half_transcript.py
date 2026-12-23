"""Public strike histories, exact small CRT checks and uniform finite-size bounds."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import ceil, comb, isqrt, prod

from prime_norm_section_shift import log_bounds


PRIMES = (5, 7, 11)
PERIOD = prod(PRIMES)
LOW, HIGH = F(".69314"), F(".69315")
N = 2_676_000
SLOPE_BITS = 166_096_420+368
V = F(".2811039304")
CAPACITY = 2**21


def log_floor(x):
    assert x >= 1
    return log_bounds(x)[0]


def log_ceiling(x):
    power = 0
    while x >= 2:
        power += 1
        x /= 2
    return power*HIGH+log_bounds(x)[1]


def bounds(bits, cap, order, moment, mass):
    ratio = F("1.782")*bits*HIGH*(1+1/(2*(bits*LOW)**2))*F(".03240017180909")
    assert log_ceiling(ratio) < mass and N < F(".08")*2**25
    mu = mass*N
    tiny_log = mu/F(".92")
    # Log error after division by the smallest product of empty probabilities.
    tail = order*(1-log_floor(order/mu))+tiny_log
    maximum_bits = bits*(cap+order)
    # The two-dimensional rectangle also incurs Q^2/(KJ) when Q exceeds K.
    rectangle = 2+max(0, maximum_bits-SLOPE_BITS-32)*HIGH
    excess = maximum_bits-SLOPE_BITS
    crude = excess*(HIGH if excess > 0 else LOW)+mu+tiny_log+rectangle
    count = F("1.25506")*2**bits/(bits*LOW)
    terms = log_ceiling(F(order+1))+order*(1+log_ceiling(count*N/order))
    refined = (bits*cap-SLOPE_BITS)*LOW+terms+tiny_log+rectangle
    if bits == 36 and cap == 1_000_000:
        assert tail > 0 and cap-moment < mu
        print("original truncation insufficient at 36", float(tail))
        return
    rare = -moment*log_floor((cap-moment)/mu)
    assert tail < -160_000*HIGH and refined < -3_000_000*HIGH and rare < -360*HIGH
    assert (crude < -5_000_000*HIGH) == (bits < 36)
    # Absorb the clipped-slope errors, division by the actual history mass and all tails.
    single = ratio*V/CAPACITY+F(1, 2**150)
    ceilings = [m*single+F(1, 2**350) for m in (1, 8, 10, CAPACITY)]
    assert ceilings[-1] < {32: F(".361"), 35: F(".395"), 36: F(".406")}[bits]
    print("bits, ratio, max guess odds", bits, float(ratio), *map(float, ceilings))
    print("guesses necessary, log2 error upper (IE, raw CRT, refined CRT, rare)",
          ceil((F(1, 2)-F(1, 2**350))/single),
          *(ceil(x/(HIGH if x < 0 else LOW)) for x in (tail, crude, refined, rare)))


def report(a, step, width):
    result = []
    for p in PRIMES:
        locations = [i for i in range(width) if (a+i*step) % p == 0]
        result.append(-1 if not locations else (width if len(locations) == width else locations[0]))
    return tuple(result)


def weight(p, width, hit, target):
    if target is None:
        if hit == -1:
            return (p-1)*(p+1-width)
        return 1 if hit == width else p-1
    if hit == -1:
        return p+1-width
    return int(hit != width and hit != target)


def full_period():
    width = 4
    raw = Counter(report(a, d, width) for a in range(PERIOD) for d in range(PERIOD))
    assert len(raw) == (width+2)**3 and raw[(width,)*3] == 1
    for target in (None, *range(width)):
        measured = raw
        if target is not None:
            measured = Counter(report(1-target*d, d, width) for d in range(PERIOD))
        for path in raw:
            expected = prod(weight(p, width, h, target) for p, h in zip(PRIMES, path))
            assert measured[path] == expected
            if target is not None and expected:
                assert expected*prod(p-1 for p in PRIMES) == raw[path]
    print("CRT pairs, full histories, fixed unit slope checks", PERIOD**2, len(raw), width*PERIOD)


def prime(n):
    return all(n % d for d in range(2, isqrt(n)+1))


def check_intersections(width, hist, target, intervals, length, slopes):
    """For every subset of reported primes, compare occupied cells with CRT."""
    total = sum(hist.values())
    checks = 0
    for size in range(1, len(PRIMES)+1):
        for axes in combinations(range(len(PRIMES)), size):
            modulus = prod(PRIMES[j] for j in axes)
            counts = Counter()
            for path, count in hist.items():
                counts[tuple(path[j] for j in axes)] += count
            for picked in product(range(-1, width+1), repeat=size):
                expected = prod(weight(PRIMES[j], width, h, target) for j, h in zip(axes, picked))
                if target is None:
                    err = abs(counts[picked]*modulus**2-expected*total)
                    assert err <= expected*modulus*(length+slopes+modulus)
                else:
                    err = abs(counts[picked]*modulus-expected*total)
                    assert err <= expected*modulus*intervals[target]
                checks += 1
    return checks


def finite_row(width):
    length, start, slopes = 83, 9, 37
    raw = Counter()
    marked = [Counter() for _ in range(width)]
    patterns = {}
    for a in range(length):
        for slope in range(start, start+slopes):
            path = report(31+12*a, 12*slope, width)
            raw[path] += 1
            outcome = tuple(prime(31+12*(a+i*slope)) for i in range(width))
            patterns.setdefault(path, Counter())[outcome] += 1
            for i, hit in enumerate(outcome):
                if hit:
                    marked[i][path] += 1
    wrong = checked = intersections = 0
    intervals = [0]*width
    for target in range(width):
        clipped = Counter()
        for z in range(target*start, length+target*(start+slopes-1)):
            n = 31+12*z
            if not prime(n):
                continue
            low = max(start, (z-length)//target+1) if target else start
            high = min(start+slopes-1, z//target) if target else start+slopes-1
            assert low <= high
            intervals[target] += 1
            wrong += high-low+1 != slopes
            for slope in range(low, high+1):
                path = report(n-12*target*slope, 12*slope, width)
                clipped[path] += 1
        assert clipped == marked[target]
    # Expand every empty constraint on each observed history by intersections.
    for target, hist in [(None, raw), *enumerate(marked)]:
        intersections += check_intersections(width, hist, target, intervals, length, slopes)
        for path in raw:
            empty = [j for j, h in enumerate(path) if h == -1]
            sums = [0]*(len(empty)+1)
            for actual, count in hist.items():
                if any(h != -1 and actual[j] != h for j, h in enumerate(path)):
                    continue
                hits = sum(actual[j] != -1 for j in empty)
                for j in range(hits+1):
                    sums[j] += comb(hits, j)*count
            partial = 0
            for j, count in enumerate(sums):
                partial += (-1)**j*count
                assert (-1)**j*(partial-hist[path]) >= 0
                checked += 1
            assert partial == hist[path]
    assert wrong and len(raw) > 1
    print("width, records, prime intervals, unclipped errors, IE, CRT", width, len(raw),
          sum(intervals), wrong, checked, intersections)
    return raw, marked, patterns


def menus(left, right):
    count = numerator = fixed = success = 0
    for a, b in product(left[0], right[0]):
        weights = [row[a]*right[0][b] for row in left[1]]
        weights += [row[b]*left[0][a] for row in right[1]]
        best = sum(sorted(weights, reverse=True)[:2])
        assert best == max(x+y for x, y in combinations(weights, 2))
        joint = [(x+y, nx*ny) for x, nx in left[2][a].items() for y, ny in right[2][b].items()]
        choices = list(combinations(range(len(weights)), 2))
        direct = max(sum(n for word, n in joint if word[i] or word[j]) for i, j in choices)
        assert direct <= best
        assert direct == max(weights[i]+weights[j]-sum(n for word, n in joint if word[i] and word[j])
                             for i, j in choices)
        success += direct
        numerator += best
        fixed += sum(weights[:2])
        count += 1
    assert numerator > fixed
    print("two-row records, best two vs fixed expected counts, best union", count,
          numerator/(83*37)**2, fixed/(83*37)**2, success/(83*37)**2)


if __name__ == "__main__":
    assert LOW < log_bounds(F(2))[0] < log_bounds(F(2))[1] < HIGH
    for depth in (32, 35, 36):
        bounds(depth, 1_000_000, 3_500_000, 50_000, F(".341" if depth < 36 else ".369"))
    bounds(36, 1_020_000, 3_700_000, 20_000, F(".369"))
    full_period()
    menus(finite_row(4), finite_row(3))
