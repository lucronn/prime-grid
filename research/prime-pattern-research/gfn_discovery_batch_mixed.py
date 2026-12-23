"""Price arbitrary mixtures of literal one-bit and two-bit GFN updates."""

from fractions import Fraction as Q
from itertools import product
from math import ceil

from gfn_discovery_batch_paircheck import (
    BLOCKS, GOOD, PRICE, ROWS, SLOTS, YEAR, probability_upper,
)

CLASSES = range(8)
WIDTH = 131_072
TRIALS = ((Q(1), 1_562_424, 1_450_424), (Q(".99"), 1_578_221, 1_465_113))


def partitions(length):
    if length == 0:
        yield ()
    for size in (1, 2):
        if size <= length:
            for rest in partitions(length-size):
                yield (size, *rest)


def enclosures():
    """Try both block cuts independently, including the two asymmetric cases."""
    forced = 0
    for left, right in product(range(2), repeat=2):
        width = 8+left+right
        for word in range(1 << width):
            if (word >> (5+right)) % 8 in (0, 7):
                continue
            assert min(word, 2**width-word) > 25
            forced += 1
    # Cropping to inner groups can drop the sole nonconstant leading bit.
    assert int("0100000000"[2:-2], 2) == 0
    # The 12 interior bits have one extra bit at either end to allow a cut.
    tested = lost = 0
    for pattern in partitions(14):
        owner = [j for j, size in enumerate(pattern) for _ in range(size)]
        ranges = []
        for start in range(1, 6):
            first, last = owner[start], owner[start+7]
            if first == owner[0] or last == owner[13]:
                continue
            ranges.append((first, last))
        lost = max(lost, 5-len(ranges))
        assert len(ranges) >= 3
        for step, size in enumerate(pattern):
            # A mark assigned here can only extend through exact successors.
            for stop in range(step, len(pattern)):
                possible = sum(a <= step <= b <= stop for a, b in ranges)
                assert possible <= size + sum(pattern[step+1:stop+1])
                tested += 1
    assert forced == 1728 and lost == 2
    print("Enclosed words, partition checks, maximal loss", forced, tested, lost)


def tag_traces():
    """Reduced cyclic states. Compare both widths together over a FIFO cache."""
    cases = repeats = cross = missing = 0
    for pattern in partitions(9):
        ends = []
        pos = 0
        for size in pattern:
            pos += size
            ends.append((size, pos))
        for raw in range(512):
            bits = (1 << 9) | raw
            tags = [(bits >> (9-i)) % 8 for i in range(1, 10)]
            cache = {1: 0}
            seen = set()
            state = 1
            charges = {}
            mass = 0
            entrance = None
            for size, end in ends:
                start = end-size
                if start >= 4 and entrance is None:
                    entrance = cache.copy()
                src = cache[state]
                state = tags[end-1] % 4
                if state not in cache:
                    if len(cache) == 2:
                        del cache[next(iter(cache))]
                    cache[state] = end
                edge = (src, cache[state], size)
                if start >= 4 and edge in seen:
                    mass += size+7
                    repeats += 1
                    for pos in range(start, end):
                        assert pos not in charges
                        charges[pos] = 8 if pos == end-1 else 1
                        if tags[pos] not in tags[4:pos]:
                            assert src in entrance.values() and cache[state] in entrance.values()
                            cross += 1
                seen.add(edge)
            assert mass == sum(charges.values())
            duplicates = 5-len(set(tags[4:]))
            fresh = [pos for pos in charges if tags[pos] not in tags[4:pos]]
            for weight in (1, 8):
                assert sum(charges[j] == weight for j in fresh) <= 2*len(entrance)
            assert mass <= 8*duplicates+18*len(entrance)
            missing += mass > 8*duplicates
            cases += 1
    assert cross and missing
    print("Reduced cache traces", cases, repeats, cross, missing)


def digit_limits(width):
    """At maximal charge a fixed target has valuation 0 or -1 at both places."""
    maxima = []
    for valuation in (0, -1):
        row = []
        for digit in range(1 << width):
            high = 0
            # Seven earlier starts are free. Enumerate the starts in this step.
            for length in (6, 7, 8):
                for suffix in range(1 << length):
                    if abs((1 << length)*valuation+suffix) > 25:
                        continue
                    bits = f"{digit:0{width}b}{suffix:0{length}b}"
                    count = sum(bits[pos:pos+3] not in ("000", "111")
                                for pos in range(len(bits)-7))
                    high = max(high, 7+count)
            row.append(high)
        maxima.append(tuple(row))
    assert maxima[0] == ((7, 8) if width == 1 else (7, 9, 8, 9))
    assert maxima[1] == maxima[0][::-1]
    return maxima


def capacities(width):
    heights = [Q("2.085")+Q("49.915")/2**r for r in CLASSES]
    base, log3 = Q("39.59"), Q("1.585")
    digits = range(1 << width)
    limits = digit_limits(width)
    self_use, directed = [], {}
    power = 1 << width
    for r, source in enumerate(heights):
        fixed = sum(((power-1)*source + Q(1, 2) + d*log3)//base for d in digits)
        self_use.append((r+width)*fixed)
        for s, target in enumerate(heights):
            lanes = [(power*source + d*log3 + target)//base for d in digits]
            weight = (min(6, s)+width)*sum(lanes)
            if s == 7:
                for row in limits:
                    weight = max(weight, sum(a*b for a, b in zip(lanes, row)))
            directed[r, s] = weight
    return directed, self_use


def potential(states, edges):
    """Find nonnegative p with p[old] >= excess + p[new] and check all edges."""
    p = dict.fromkeys(states, 0)
    for _ in range(len(p)):
        previous = p.copy()
        for old, new, excess in edges:
            p[old] = max(p[old], excess+previous[new])
        if p == previous:
            break
    assert all(p[old] >= excess+p[new] for old, new, excess in edges)
    return p


def certify(width):
    a, fixed = capacities(width)
    joint = max(a[r, s]+a[s, r] for r, s in a)
    # Twice the single-slot price, from a pair of opposing transfers.
    diagonal = max(a[r, s]+a[s, r]+fixed[s]+fixed[r] for r, s in a)
    changes = [(r, x, 2*(a[r, x]+fixed[x])-diagonal) for r, x in a]
    single = potential(CLASSES, changes)
    edges = []
    for r, s, x in product(CLASSES, repeat=3):
        edges.append(((r, s), (x, s), a[x, s]+a[s, x]-joint))
        edges.append(((r, s), (r, x), a[r, x]+a[x, r]-joint))
    for r, s, x, y in product(CLASSES, repeat=4):
        weight = a[x, y]+a[y, x]+a[r, y]+a[s, x]
        edges.append(((r, s), (x, y), weight-2*joint))
    pair = potential(a, edges)
    assert single[7] == pair[7, 7] == 0
    assert all(pair[i, j] == pair[j, i] for i, j in pair)
    assert not any(p for (r, s), p in pair.items() if r and s)
    failures = sum(excess > 0 for _, _, excess in edges)
    assert failures
    cap = (SLOTS-1)*joint+Q(diagonal, 2)
    # A coarse counting comparison. Each arrival meets at most C-1 survivors
    # in both directions and one old value per changed slot in one direction.
    naive = 2*SLOTS*max(a.values())+max(fixed)
    print("Width, self caps, 2p, J row 0", width, fixed, list(single.values()),
          [pair[0, s] for s in CLASSES])
    print("Pair, twice individual, no-potential failures, cap, naive",
          joint, diagonal, failures, cap, naive)
    return cap


def campaign(one, two):
    # Distribute the ninth charge over the first position of each two-bit step.
    marks = 90_000-2*SLOTS-2
    assert marks == 89_600
    assert 20*(GOOD-1)**14 < (ROWS*BLOCKS)**14 <= 20*GOOD**14
    total = one+two

    def load(count):
        return max(0, GOOD-(ROWS-count)*BLOCKS)*marks

    # Independent consequences for purely grouped paths and untouched binary records.
    for cap, floor in ((one, 90_000), (two, marks)):
        for factor in ((1,) if cap == one else (1, Q(3, 2), 2)):
            budget = YEAR//(PRICE*factor)
            paths = (ROWS*BLOCKS-GOOD+budget*cap//floor)//BLOCKS
            live = GOOD-(ROWS-paths)*BLOCKS
            assert live*floor <= budget*cap < (live+BLOCKS)*floor
            percentages = [ceil(probability_upper(paths, d)*10**6)/10**4
                           for d, _, _ in TRIALS]
            print("Single width, price factor, paths, upper %", cap, factor, paths, percentages)

    for multiplier in (1, Q(3, 2), 2):
        assert total > multiplier*one
        budget = YEAR//(PRICE*multiplier)
        # For t<=2, replacing a touched admission by up to two untapped
        # ones never compensates for its larger mark allowance.
        extra = (YEAR/PRICE-budget*multiplier)//1
        available = budget*total+extra*one
        paths = (ROWS*BLOCKS-GOOD+available//marks)//BLOCKS
        assert load(paths) <= available < load(paths+1)
        print("Multiplier, touched, ordinary, path ceiling", multiplier, budget, extra, paths)
        for density, jobs, half in TRIALS:
            upper = probability_upper(paths, density)
            assert (upper < Q(1, 2)) == (multiplier == 2)
            required = ceil(load(half)/total)
            print("Density, upper %, admission floor at quota and first allowed half",
                  str(density), ceil(upper*10**6)/10**4, ceil(load(jobs)/total), required)
            if multiplier == 1:
                minimum = ceil((load(half)-budget*one)/two)
                assert one*budget+two*(minimum-1) < load(half) <= one*budget+two*minimum
                print("Touched floor, fraction, relaxed multiplier ceiling, ms",
                      minimum, minimum/budget, float(total*YEAR/(PRICE*load(half))),
                      float(1000*total*YEAR/load(half)))
            if multiplier == 2:
                shortfall = load(half)-available
                assert shortfall > 0
                print("Uncovered marks, bits per path in one span or isolated, percent",
                      ceil(shortfall), ceil(shortfall/half)-7, ceil(shortfall/(8*half)),
                      float(100*shortfall/(8*half*WIDTH*BLOCKS)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable certificate checks")
    enclosures()
    tag_traces()
    campaign(certify(1), certify(2))
