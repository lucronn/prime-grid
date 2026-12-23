"""Transpose the twisted product, query intervals, and verify radix-rank bounds."""

from collections import Counter
from itertools import product
from math import isqrt
from random import Random

from prime_norm_window_middle_lanes import Tower, convolution
from prime_norm_window_sections import rank, toggle
from prime_norm_window_strips import R, b, f


def roots(poly, y):
    """Inclusive inverse image of [0,y], empty when the lower bound exceeds the upper."""
    if y < 0:
        return 0, -1
    if poly is f:
        size = isqrt(8*y+1)
        return -((size+1)//4), (size-1)//4
    size = isqrt(9*y+1)
    return -((size-1)//9), (size+1)//9


def axis(poly, cap):
    low, high = roots(poly, cap-1)
    return [poly(i) for i in range(low, high+1)]


def word(poly, targets, cap):
    support = set()
    values = axis(poly, cap)
    for level in targets:
        for energy in values:
            e = level-energy
            if 0 <= e < cap:
                toggle(support, e)
    return support


def transpose():
    stats = Counter()
    for bins, size in ((2, 9), (4, 15)):
        field = Tower(bins, size)
        delta, offset = 12, 48
        h = size*delta
        cap = bins*h-offset
        levels = [cap-36+6*d+2*i for d, i in product(range(4), range(2))]
        masks = [levels, levels[1::2], levels[3:], levels+levels, levels[:1]]
        for poly, mask in product((f, b), masks):
            other = b if poly is f else f
            values = set(axis(poly, cap))
            positions = axis(other, cap)
            for u in (-1, 0, 1):
                targets = [t+delta*u for t in mask]
                expected = word(poly, targets, cap)
                assert bool(expected) == (mask != levels+levels)
                actual = set()
                for e in range(cap):
                    # Transpose the residue and quotient carry into the omitted axis.
                    result = 0
                    missing = 0
                    for t in mask:
                        residue = (t-e) % delta
                        for energy in range(residue, cap, delta):
                            if energy not in values:
                                continue
                            x = energy if poly is f else e
                            power = field.zeta((energy+e-t)//delta-u)
                            result ^= field.mul(power, field.weight(x+offset < h))
                            missing ^= power
                    if result & 1:
                        actual.add(e)
                    stats["unweighted"] += (missing ^ result) & 1
                    stats["entries"] += 1
                assert actual == expected
                stats["reversed"] += actual != word(poly, [t-delta*u for t in mask], cap)
                left = [(x, field.weight(x+offset < h)) for x in axis(f, cap)]
                right = [(v-t, 1) for t in mask for v in axis(b, cap)]
                full = convolution(field, left, right, delta)
                answer = sum(e in actual for e in positions) % 2
                assert field.answers(full, u) == answer
                stats["odd"] += answer
                stats["full"] += 1
    assert stats["reversed"] and stats["unweighted"] and stats["odd"]
    print("transposed", dict(stats))


def prefix_table(mask):
    table = [0]
    for bit in mask:
        table.append(table[-1]+bit)
    return table


def cumulative(poly, base, stride, prefix, endpoint, stats, begin=0):
    """Sum # {unary <= target - endpoint} over the selected ranks."""
    n = len(prefix)-1
    initial = base+begin*stride-endpoint
    left, right = roots(poly, initial)
    last_left, last_right = roots(poly, base+(n-1)*stride-endpoint)
    total = (prefix[n]-prefix[begin])*(right-left+1)
    changes = left-last_left+last_right-right
    stats["changes"] += changes
    if changes > 2:
        stats["fallbacks"] += 1
        total = 0
        for i in range(begin, n):
            if prefix[i+1] != prefix[i]:
                lo, hi = roots(poly, base+i*stride-endpoint)
                total += hi-lo+1
        return total
    for side in (range(last_left, left), range(right+1, last_right+1)):
        for j in side:
            first = begin+(poly(j)-initial+stride-1)//stride
            assert begin < first < n
            total += prefix[n]-prefix[first]
    return total


def intervals():
    rng = Random(273)
    stats = Counter()
    for poly in (f, b):
        for y in range(-3, 512):
            left, right = roots(poly, y)
            direct = [i for i in range(-32, 33) if poly(i) <= y]
            assert direct == list(range(left, right+1))
            stats["inverse"] += 1
        scale, n, stride = 8192, 16, 4
        period = scale**2//2**18
        for d, shift in product(range(4), (-1, 0, 1)):
            base = (3640+d)*period+shift*period//2
            values = sorted(axis(poly, base+n*stride))
            for mask in ([1]*n, [i % 2 for i in range(n)], [rng.randrange(2) for _ in range(n)]):
                prefix = prefix_table(mask)
                selected = [base+i*stride for i, active in enumerate(mask) if active]
                positions = sorted(t-x for t in selected for x in values if x <= t)
                tests = [(0, 2048*period), (base-2, base+1), (base+1, base+n*stride)]
                for i in (0, n-1):
                    for sign in (-1, 1):
                        j = sign*(scale//15 if poly is f else scale//30)
                        point = base+i*stride-poly(j)
                        tests.extend(((point, point+1), (point-1, point), (0, point)))
                for low, high in tests:
                    before = stats["fallbacks"]
                    actual = (cumulative(poly, base, stride, prefix, low, stats)
                              -cumulative(poly, base, stride, prefix, high, stats))
                    if high <= 2048*period:
                        assert stats["fallbacks"] == before
                        stats["interior"] += 1
                    direct = sum(low <= e < high for e in positions)
                    assert actual == direct
                    stats["inclusive end"] += any(e == high for e in positions)
                    stats["ranges"] += 1
    assert stats["fallbacks"] and stats["inclusive end"]
    print("intervals", dict(stats))


def degrees(entries, width):
    rows = Counter(e//width for e in entries)
    cols = Counter(e % width for e in entries)
    return max(rows.values()), max(cols.values())


def prefix_rank(raw, cap, width, errors):
    """Binary exclusive prefix with the actual carry between successive rows."""
    support = Counter()
    for e in raw:
        if e < cap:
            row, col = divmod(e, width)
            support[row] |= 1 << col
    changes = Counter()
    for e in errors:
        row, col = divmod(e, width)
        changes[row] |= 1 << col
    mask = (1 << width)-1
    carry = 0
    rows = []
    for row in range(cap//width):
        value = support[row]
        distance = 1
        while distance < width:
            value ^= (value << distance) & mask
            distance *= 2
        value ^= carry
        rows.append((((value << 1) | (carry & 1)) & mask) ^ changes[row])
        carry = mask if value >> (width-1) else 0
    return rank(rows)


def check_rank(entries, width, stats):
    rows = Counter()
    for e in entries:
        row, col = divmod(e, width)
        rows[row] |= 1 << col
    binary = rank(list(rows.values()))
    r, c = degrees(entries, width)
    assert binary*r*c >= len(entries)
    stats["ranks"] += 1
    stats["minimum"] = min(stats.get("minimum", binary), binary)
    # For a binary matrix, Cauchy on each row controls its squared operator norm.
    vector = [(j % 7)-3 for j in range(width)]
    out = Counter()
    for e in entries:
        row, col = divmod(e, width)
        out[row] += vector[col]
    assert sum(y*y for y in out.values()) <= r*c*sum(y*y for y in vector)
    return binary


def radix():
    stats = Counter()
    for scale, poly in product((4096, 8192), (f, b)):
        period = scale**2//2**18
        cap = 2048*period
        targets = [(3636+i)*period+2*i for i in (0, 1, 3, 7, 11)]
        raw = word(poly, targets, 3648*period)
        entries = {e for e in raw if e < cap and e % 2 == 0}
        counts = Counter(t-poly(i) for t in targets for i in range(-scale//8, scale//8)
                         if 0 <= t-poly(i) < cap and (t-poly(i)) % 2 == 0)
        assert {e for e, m in counts.items() if m % 2} == entries
        stats["cancelled"] += len(counts)-len(entries)
        stats["private"] += sum(m == 1 for m in counts.values())
        for width in (scale//8, scale//2, scale, 2*scale):
            size = len(targets)
            r, c = degrees(entries, width)
            assert r <= 2*size*(1+8*width/scale)
            assert c <= 4*size*(1+scale/width)
            baseline = check_rank(entries, width, stats)
            assert prefix_rank(raw, cap, width, ()) >= baseline
            flips = sorted(entries)[:len(entries)//8]
            recovered = entries-set(flips)
            assert prefix_rank(raw, cap, width, flips) >= check_rank(recovered, width, stats)
            stats["prefixes"] += 2
            for strategy in ("row", "column", "erase"):
                changed = set(entries)
                errors = len(entries)//8
                ordered = sorted(entries)
                for i in range(errors):
                    if strategy == "erase":
                        changed.remove(ordered[i])
                    elif strategy == "row":
                        changed.add(2*i)
                    else:
                        changed.add(i*width % cap)
                added = changed-entries
                bad_rows = Counter(e//width for e in added)
                bad_columns = Counter(e % width for e in added)
                kept = {e for e in changed if bad_rows[e//width] <= r and bad_columns[e % width] <= c}
                assert len(kept) >= len(entries)-3*errors
                assert check_rank(kept, width, stats)*4*r*c >= len(entries)-3*errors
                stats["attacks"] += 1
    # If e may be odd the singular b roots can outnumber the four odd roots.
    for width in (256, 1024, 4096):
        histogram = Counter(b(i) % width for i in range(width))
        assert max(count for key, count in histogram.items() if key % 2 == 0) <= 4
        assert max(histogram.values()) > 4
        stats["singular"] += 1
    print("digits", dict(stats))


def contraction():
    stats = Counter()
    scale = 16384
    period = scale**2//2**18
    boundary = 2048*period
    xaxis = set(axis(f, 3648*period))
    vaxis = set(axis(b, 3648*period))
    # Include a true horizontal energy as a second split to stress ties.
    alternate = max(x for x in xaxis if x <= boundary
                    and any(3636*period <= x+y < 3647*period for y in vaxis))
    n, stride = 16, 4
    for cut in (boundary, alternate):
        other_cut = 3648*period-cut
        starts = [3640*period, 3642*period, 3644*period]
        starts.extend(cut+y for y in vaxis if 3636*period <= cut+y < 3647*period)
        starts.extend(x+y for x in xaxis if cut-12*period <= x < cut
                      for y in vaxis if y < other_cut and 3636*period <= x+y < 3647*period)
        for base in sorted(set(starts)):
            for mask in ([1]*n, [i % 2 for i in range(n)], [1]+[0]*(n-1)):
                prefix = prefix_table(mask)
                total = 0
                for poly, omitted, cap in ((b, xaxis, cut), (f, vaxis, other_cut)):
                    for e in omitted:
                        if e >= cap:
                            continue
                        first = 0 if poly is b else max(0, (cut+e-base+stride-1)//stride)
                        if first >= n:
                            continue
                        total += (cumulative(poly, base, stride, prefix, e, stats, first)
                                  -cumulative(poly, base, stride, prefix, e+1, stats, first))
                        stats["point reads"] += 1
                expected = sum(bit for i, bit in enumerate(mask)
                               for y in vaxis if base+i*stride-y in xaxis)
                assert expected == total
                overlap = sum(mask[i] for i in range(n) for y in vaxis
                              if y < other_cut and base+i*stride-y in xaxis and base+i*stride-y < cut)
                stats["overlap errors"] += overlap % 2
                stats["ties"] += sum(mask[i] for i in range(n) if cut in xaxis and base+i*stride-cut in vaxis)
                stats["masks"] += 1
    print("contraction", dict(stats))
    assert stats["overlap errors"] and stats["ties"] and not stats["fallbacks"]


def feedback():
    stats = Counter()
    for poly in (f, b):
        values = axis(poly, 16384)
        for taps in ((0,), (0, 1), (0, 2, 3), (0, 1, 3, 5), (0, 10**9)):
            for targets in ((20000,), (20000, 20001), (20000, 20001, 20005)):
                merged = set()
                for t, lag in product(targets, taps):
                    toggle(merged, t+lag)
                assert merged and min(merged) == min(targets)
                # Use the same unary clip before and after distributing the taps.
                input_word = set()
                for t, energy in product(targets, values):
                    toggle(input_word, t-energy)
                filtered = set()
                for e, lag in product(input_word, taps):
                    toggle(filtered, e+lag)
                direct = Counter(t-energy for t, energy in product(merged, values))
                assert filtered == {e for e, count in direct.items() if count % 2}
                stats["products"] += 1
                stats["taps removed"] += len(targets)*len(taps)-len(merged)
                stats["private"] += sum(count == 1 for count in direct.values())
    assert stats["taps removed"]
    print("feedback", dict(stats))


def components():
    stats = Counter()
    scale = 8192
    period = scale**2//2**18
    zone = 128*period, 1250*period
    rng = Random(271)
    for poly, m in product((f, b), (2, 5, 16)):
        targets = [3636*period+2*i for i in range(m)]
        limit = scale//(8*m)
        bits = word(poly, targets, 3648*period)
        groups = []
        for e in sorted(e for e in bits if zone[0] <= e < zone[1]):
            if not groups or e-groups[-1][-1] > limit:
                groups.append([])
            groups[-1].append(e)
        assert max(map(len, groups)) <= m
        interior = [group for group in groups
                    if group[0] >= zone[0]+limit and group[-1] < zone[1]-limit]
        assert len(interior) > scale//128
        stats["clusters"] += len(interior)
        for step in (1, 2, 11):
            taps = set(range(0, limit+1, step)) | {limit}
            first = [group[0] for group in interior]
            last = [group[-1]+limit for group in interior]
            assert len(set(first+last)) == 2*len(interior)
            errors = set(rng.sample(first+last, 9))
            for changes in (set(), errors):
                source = bits ^ changes
                for edge in (first, last):
                    kept = sum(sum(e-lag in source for lag in taps) % 2 for e in edge)
                    assert kept >= len(interior)-len(changes)
                    stats["endpoints"] += len(edge)
                    stats["damaged"] += len(edge)-kept
                damaged_output = set(first[:3]+last[-4:])
                count = sum((sum(e-lag in source for lag in taps)+(e in damaged_output)) % 2
                            for e in first+last)
                assert count >= 2*(len(interior)-len(changes))-len(damaged_output)
                stats["output checks"] += 1
    assert stats["damaged"]
    print("components", dict(stats))


def interval_cost():
    stats = Counter()
    for width in range(1, 11):
        spans = [(1 << end)-(1 << start) for end in range(1, width+1) for start in range(end)]
        distance = {0: 0}
        queue = [0]
        for current in queue:
            for span in spans:
                new = current ^ span
                if new not in distance:
                    distance[new] = distance[current]+1
                    queue.append(new)
        assert len(queue) == 1 << width
        for mask, cost in distance.items():
            assert (mask ^ (mask << 1)).bit_count() == 2*cost
            stats["words"] += 1
    print("linear interval cost", dict(stats))


def physical():
    for j in (-59, -32, 0, 32, 56):
        # With N <= 2^31, the pruned stable rank exceeds 5T/(8192*8*N*(9+8z+1/z)).
        num, den = 2**max(j, 0), 2**max(-j, 0)
        product_bound = 8192*8*2**31*(9*num*den+8*num*num+den*den)
        assert 5*num*den*2**104 > product_bound
        if j == 0:
            assert 5*num*den*2**49 > product_bound
    assert R-104 == 166096300
    assert 31+17+R//2 < R-16
    assert 80_000_000+31+18+R//2 < R-16
    assert 159847034 < R-4
    for multiplier, low, high, unit in ((9, 33, 39, 1024), (2, 9, 10, 128)):
        assert multiplier*low**2*2**18 > (3648-1201)*unit**2
        assert multiplier*high**2*2**18 < (3636-201)*unit**2
        assert 2*(high-low)*128 > unit
    assert 9*2386*32**2 > 9**2*2**18
    assert 8*2386*4**2 > 2**18
    print("radix lower exponent", R-104, "central", R-49)


if __name__ == "__main__":
    transpose()
    intervals()
    radix()
    contraction()
    feedback()
    components()
    interval_cost()
    physical()
