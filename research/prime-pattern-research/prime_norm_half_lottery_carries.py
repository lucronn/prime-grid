"""Exact carry masks, real rounding, and tests of direction compression."""

from collections import Counter
from itertools import product
from math import gcd, isqrt, log2
from random import Random

from pell import floor_sum
from prime_norm_half_jump import positive
from prime_norm_half_lottery_lines import direct, first, interval, invert, second


TARGETS = (0, 1, 13, 516, 12345)


def centered(value, size):
    return (value+size//2) % size-size//2


def two_part(value):
    return value & -value


def lines(target, branch, size):
    """Index one branch by the last affine slope, including its quadratic carry."""
    period = 4*size
    result = {}
    for r in range(-size//2, size//2):
        s = centered(invert(target-first(r, branch), size), size)
        carry, rem = divmod(target-first(r, branch)-second(s), size)
        assert not rem
        unit = pow(16*s+3, -1, period)
        slope = (1-6*branch-12*r-6*size)*unit % period
        assert slope % 4 == (3, 1)[branch] and slope not in result
        result[slope] = (carry*unit % period, r, s)
    return result


def endpoints(remaining):
    root = isqrt(9+32*remaining)
    return -((root+3)//16), (root-3)//16


def high_bins(target, e, size, x, bounds):
    """Shared real bracket across a whole block of low inputs."""
    left = max(bounds.start, x*size-size//2)
    right = min(bounds.stop-1, x*size+size//2-1)
    nearest = max(left, min(0, right))
    outer = endpoints(target-first(nearest, e))
    inner = endpoints(target-max(first(left, e), first(right, e)))
    bins = set()
    for u, v in zip(outer, inner):
        low, high = sorted(((u+size//2)//size, (v+size//2)//size))
        bins.update(range(low, high+1))
    return bins


def real_reader(target, e, size, stats):
    plane = lines(target, e, size)
    bounds = interval(6, 6*e-1, e-target)
    if not bounds:
        return set(), set(), 0
    start = (bounds.start+size//2)//size
    stop = (bounds.stop-1+size//2)//size+1
    hits, tangent = set(), set()
    count = 0
    for x in range(start, stop):
        bins = high_bins(target, e, size, x, bounds)
        stats["blocks"] += 1
        stats["bins"] += len(bins)
        for slope, (intercept, r, s) in plane.items():
            v = r+size*x
            if v not in bounds:
                continue
            for t in endpoints(target-first(v, e)):
                assert (t+size//2)//size in bins
            for y in bins:
                t = s+size*y
                difference = first(v, e)+second(t)-target
                valid = (y-intercept-slope*x) % (4*size) == 0
                assert valid == (difference % (4*size**2) == 0)
                if valid:
                    count += 1
                    if not difference:
                        hits.add((v, t))
                if not difference and (y-intercept-(slope+6*size)*x) % (4*size) == 0:
                    tangent.add((v, t))
    return hits, tangent, count


def reader_checks():
    rng = Random(173)
    targets = set(range(64)) | {516} | set(range(65, 4096, 197))
    for i in range(24):
        targets.add(first(rng.randint(-96, 96), i % 2)+second(rng.randint(-96, 96)))
    reference = positive(96*max(targets)+31)
    for h in range(1, 7):
        stats = Counter()
        for target in sorted(targets):
            sites, survivors = 0, 0
            for e in (0, 1):
                exact = {(v, t) for v, t, _ in direct(e, target, 1, 1)}
                hits, tangent, count = real_reader(target, e, 2**h, stats)
                assert hits == exact
                stats["tangent misses"] += len(exact-tangent)
                sites += len(hits)
                survivors += count
            assert reference[96*target+31] == sites
            stats["sites"] += sites
            stats["odd"] += sites % 2
            stats["survivors"] += survivors
            stats["parity errors"] += (survivors-sites) % 2
        print("reader", h, len(targets), dict(stats))


def rotate(mask, shift, period):
    shift %= period
    return ((mask << shift) | (mask >> (period-shift))) & ((1 << period)-1)


def cyclic_product(left, right, period):
    value = 0
    while right:
        bit = two_part(right)
        value ^= rotate(left, bit.bit_length()-1, period)
        right -= bit
    return value


def weight(index, stride):
    """u-order of the Newton product for this many consecutive directions."""
    total = index
    step = 2
    while step <= index:
        total += (step//2)*(index//step)
        step *= 2
    return stride*total


def cutoff(period, stride):
    low, high = 0, period//stride
    while low+1 < high:
        mid = (low+high)//2
        if weight(mid, stride) < period:
            low = mid
        else:
            high = mid
    return high


def interpolation(period, stride, count):
    """Division-free Gaussian binomials and the corresponding Lagrange masks."""
    length = period//stride
    choose = [[1]]
    for n in range(1, length):
        last = choose[-1]
        row = [last[i] ^ rotate(last[i-1], (n-i)*stride, period) for i in range(1, n)]
        choose.append([1, *row, 1])
    columns = []
    for k in range(length):
        if k < count:
            columns.append([int(k == i) for i in range(count)])
            continue
        column = []
        for i in range(count):
            coeff = cyclic_product(choose[k][i], choose[k-i-1][count-i-1], period)
            column.append(rotate(coeff, stride*(count-i)*(count-i-1)//2, period))
        columns.append(column)
    return columns


def mask_row(masks, x, period):
    value = 0
    for slope, entry in masks.items():
        value ^= rotate(entry, slope*x, period)
    return value


def compression_checks():
    for h in range(1, 7):
        size = 2**h
        period = 4*size
        for stride in (2, 4):
            stats = Counter()
            count = cutoff(period, stride)
            columns = interpolation(period, stride, count)
            assert weight(count-1, stride) < period <= weight(count, stride)
            for k, column in enumerate(columns):
                masks = {i*stride: value for i, value in enumerate(column)}
                for x in range(period//stride):
                    assert mask_row(masks, x, period) == 1 << (k*stride*x % period)
                    stats["columns"] += 1
            short = interpolation(period, stride, count-1)[count-1]
            shorter = {i*stride: value for i, value in enumerate(short)}
            assert mask_row(shorter, count-1, period) != 1 << (stride*(count-1)**2 % period)
            for target in TARGETS:
                branches = [lines(target, e, size) for e in range(2)]
                groups = [branches[0] | branches[1]] if stride == 2 else branches
                for group in groups:
                    origin = min(group)
                    original = {slope: 1 << data[0] for slope, data in group.items()}
                    compressed = {origin+stride*i: 0 for i in range(count)}
                    for slope, (shift, _, _) in group.items():
                        for i, coeff in enumerate(columns[(slope-origin)//stride]):
                            compressed[origin+stride*i] ^= rotate(coeff, shift, period)
                    for x in range(period):
                        assert mask_row(original, x, period) == mask_row(compressed, x, period)
                        stats["entries"] += period
                    stats["original bits"] += len(group)
                    stats["compressed bits"] += sum(value.bit_count() for value in compressed.values())
            print("compression", h, stride, count, dict(stats))


def classes(plane, period, ratio):
    modulus = period//ratio
    precision = period//(2*ratio**2)
    assert precision >= 2 and modulus >= 4
    groups = {}
    for slope, (shift, r, s) in plane.items():
        groups.setdefault(slope % modulus, []).append((r, s, shift))
    bad = set()
    for t, group in groups.items():
        assert len(group) == ratio
        ordered = sorted(group)
        r0, s0, d0 = ordered[0]
        for i, (r, s, shift) in enumerate(ordered):
            diff, rem = divmod(s-s0, modulus//4)
            assert not rem and r-r0 == i*(modulus//4)
            assert (ratio*(shift-d0)-i*t+diff) % (modulus//2) == 0
        if len({shift % precision for _, _, shift in group}) < ratio:
            bad.add(t)
            assert any(abs(centered(k*t, modulus//2)) < ratio for k in range(1, ratio))
    assert len(bad) <= 2*ratio*(ratio-1)
    return groups, bad


def direction_checks():
    stats = Counter()
    for h, target in product((6, 8, 10, 12), TARGETS):
        size = 2**h
        plane = lines(target, 0, size) | lines(target, 1, size)
        for ratio in (2, 4, 8, 16):
            if ratio**2 > size:
                continue
            groups, bad = classes(plane, 4*size, ratio)
            stats["groups"] += len(groups)
            stats["bad"] += len(bad)
            stats["intercepts"] += len(plane)
    print("classes", dict(stats))


def orders(plane, roots, period):
    return {slope: (period if slope in roots else sum(two_part(slope-j) for j in roots))
            for slope in plane}


def apply_roots(rows, roots, period):
    for root in roots:
        rows = [right ^ rotate(left, root, period) for left, right in zip(rows, rows[1:])]
    return rows[0]


def u_order(mask, period):
    """Substitute z=1+u by binary subset summation, returning the first live bit."""
    width = 1
    while width < period:
        left_mask = ((1 << period)-1)//((1 << width)+1)
        mask ^= (mask >> width) & left_mask
        width *= 2
    return two_part(mask).bit_length()-1 if mask else period


def extraction(plane, competitors, stride, period, ratio, groups, bad, stats):
    modulus = period//ratio
    precision = modulus//(2*ratio)
    roots = competitors | {slope for slope in plane if slope % modulus in bad}
    if len(roots) >= len(plane):
        stats["blocked"] += 1
        return
    valuations = orders(plane, roots, period)
    pivot = min(valuations, key=valuations.get)
    low = valuations[pivot]
    assert low <= weight(len(roots), stride)
    t = pivot % modulus
    isolator = sorted(set(groups)-{t})
    cost = weight(len(isolator), stride)
    if low+cost+precision > period:
        stats["blocked"] += 1
        return
    combined = sorted(roots)+isolator
    selected = 0
    for slope, (shift, _, _) in plane.items():
        value = valuations[slope]+sum(two_part(slope-j) if slope != j else period for j in isolator)
        if slope % modulus == t and valuations[slope] == low:
            assert value == low+cost
            selected ^= 1 << (shift % precision)
        else:
            assert value >= low+cost+precision
    assert selected
    masks = {slope: 1 << values[0] for slope, values in plane.items()}
    rows = [mask_row(masks, x, period) for x in range(len(combined)+1)]
    observed = apply_roots(rows, combined, period)
    assert u_order(observed, period) == low+cost+u_order(selected, precision)
    stats["extractions"] += 1
    stats["positive extra order"] += selected.bit_count() % 2 == 0


def annihilator_checks():
    rng, stats = Random(173), Counter()
    for period in (8, 16):
        odds = range(1, period, 2)
        for bits in range(2**len(odds)-1):
            selected = {slope for i, slope in enumerate(odds) if bits >> i & 1}
            for roots in (selected, selected | {0}):
                assert min(orders(odds, roots, period).values()) <= weight(len(roots), 2)
                stats["greedy"] += 1
    for h, target, stride in product((6, 7, 8), TARGETS, (2, 4)):
        size, period = 2**h, 4*2**h
        plane = lines(target, 0, size)
        if stride == 2:
            plane.update(lines(target, 1, size))
        count = cutoff(period, stride)
        for ratio in (2, 4, 8):
            if ratio**2 > size or weight(period//ratio//stride-1, stride) >= period:
                continue
            groups, bad = classes(plane, period, ratio)
            competitors = [set(), {0}, set(sorted(plane)[:count//4])]
            competitors.extend(set(rng.sample(range(period), rng.randint(0, count))) for _ in range(8))
            for roots in competitors:
                extraction(plane, roots, stride, period, ratio, groups, bad, stats)
    print("annihilators", dict(stats))


def check_column(target, size, x, y):
    for e in (0, 1):
        left, right = x*size-size//2, x*size+size//2-1
        closest = max(left, min(0, right))
        for v in (left, closest, right):
            remaining = target-first(v, e)
            assert remaining >= 0
            top = endpoints(remaining)[1]
            assert (top+size//2)//size == y


def coverage_checks():
    stats = Counter()
    for h in range(1, 6):
        size = 2**h
        period = 4*size
        top = 2**(4*h+20)
        target = second(top)+13
        assert 96*target+31 > (2**24*size**4)**2
        for a, b in product(range(period), repeat=2):
            first_y = top//size-2
            y = first_y-(first_y-b) % period
            vmax = interval(6, -1, second(size*y)-target).stop-1
            x = a+period*((vmax-size*a+size*period//2)//(size*period))
            check_column(target, size, x, y)
            stats["single"] += 1
            if h <= 4:
                y = top//size+b
                desired = first(size*a, 0)+second(size*y)
                adjusted = desired+centered(target-desired, size*period)
                assert (adjusted-target) % (size*period) == 0
                check_column(adjusted, size, a, y)
                stats["varying"] += 1
    size = 32
    period = 4*size
    target = (size*period)**2*2561568//96
    assert (200*size**3)**2 < 96*target+31 < (201*size**3)**2
    assert 2561568 % 2304 == 1824
    for e in (0, 1):
        domain = interval(6, 6*e-1, e-target)
        columns = range(-(-domain.start//size), (domain.stop-1)//size+1)
        covered = set()
        for x in columns:
            upper = endpoints(target-first(size*x, e))[1]
            covered.add((x % period, ((upper+size//2)//size) % period))
        assert len(columns) > period**2 and (0, 0) not in covered
        stats["counter columns"] += len(columns)
        stats["counter missing"] += period**2-len(covered)
    print("real coverage", dict(stats))


def tangent_checks():
    t0, size = 9686330, 2048
    target, unit = second(t0), 16*t0+3
    norm = 96*target+31
    length = 646
    assert (length-1)**6 < norm <= length**6
    assert (2*(24*size*(4*length+1)+2))**2 < norm
    assert 12**2*length**6 < 13**2*norm
    stats = Counter(length=length)
    denominator = 4*size**2*unit
    for i, (slope, (shift, r, s)) in enumerate(lines(target, 0, size).items()):
        step = size*(1-unit*slope)
        origin = unit*(t0-s-size*shift)+r
        good = all(abs(centered(q*step, denominator))*length > denominator
                   for q in range(1, length//16+1))
        upper = origin*length-13*denominator
        below = origin*length-37*denominator-1
        modulus = denominator*length
        count = floor_sum(length, modulus, step*length, upper)
        count -= floor_sum(length, modulus, step*length, below)
        if i % 31 == 0:
            assert count == sum((upper+j*step*length)//modulus-(below+j*step*length)//modulus
                                for j in range(length))
            stats["brute"] += 1
        if good:
            assert count >= 1
            stats["good"] += 1
        stats["forced"] += count
    assert stats["good"] > size//2
    print("tangent", dict(stats))


def physical_checks():
    for h in (41_524_094, 83_048_174):
        bits = h+2
        for stride in (2, 4):
            def reaches(n):
                exponent = bits-96
                return 2*weight(n, stride)+n*stride*exponent >= 2**97

            low, high = 0, 2**96
            while low+1 < high:
                mid = (low+high)//2
                if reaches(mid):
                    high = mid
                else:
                    low = mid
            assert not reaches(low) and reaches(high)
            # The additive gap is below bits * 2^(bits-floor(bits/4)+2).
            gap_exponent = bits-bits//4+2+bits.bit_length()
            min_exponent = bits-96+low.bit_length()-1
            print("direction threshold", h, stride, "mantissa", low, high,
                  "scale", bits-96, "log K", round(bits-96+log2(low), 5),
                  "relative gap below 2^", gap_exponent-min_exponent)
    k = 166_096_420
    assert k-17 >= 4*41_524_094+24
    assert k-17 >= 2*83_048_174+54
    assert 2*(k-17)-3*83_048_174-3*11 > 3*27_682_750
    assert 2*(k-17)-3*12 > 3*110_730_923
    for b in (110_730_997, 166_096_015):
        h = 83_048_174
        assert h+2 < b < 2*h+2
        print("transport exponent", 2*h+2-b-5)


def shift_data(target, e, height, odd, stats):
    """Recover the reduced translation from the actual conic at both labels."""
    width = 2**height
    size = 32*width
    period = 4*size
    step = 4*odd
    start = lines(target, e, size)
    finish = lines(target+step*size, e, size)
    eps = min(start)
    norm = 96*target+31
    base = pow(16*start[eps][2]+3, -1, period)
    linear = 16*eps*pow(norm*base, -1, period) % period
    constant = 3*pow(norm*(3+4*eps**2), -1, period) % period
    coefficient = odd*constant*pow(base, -1, width) % width
    values, derivative = {}, {}
    for slope, (shift, r, s) in start.items():
        new, u, v = finish[slope]
        assert (r, s) == (u, v)
        inverse = pow(16*s+3, -1, period)
        assert (new-shift-step*inverse) % period == 0
        assert (norm*inverse**2-3-4*slope**2) % (2*period) == 0
        i = (slope-eps)//4
        q, rem = divmod(inverse-base-i*linear, 32)
        assert not rem
        assert ((base+linear*i)*q+16*q*q-constant*i*i) % width == 0
        value = odd*q % width
        assert values.setdefault(i % width, value) == value
        jacobian = base+linear*i+32*q
        dq = odd*(2*constant*i-linear*q)*pow(jacobian, -1, width) % width
        assert derivative.setdefault(i % width, dq) == dq
        delta = step*(base+i*linear)//4+(size//width)*value
        assert (new-shift-4*delta) % period == 0
        stats["line shifts"] += 1
    return [values[i] for i in range(width)], derivative, coefficient


def square_difference(width):
    counts = Counter(i*i % width for i in range(width))
    previous = Counter(i*i % (width//2) for i in range(width//2))
    return [counts[y]-previous[y % (width//2)] for y in range(width)]


def shift_kernel(values, derivative, coefficient, stats):
    """K has integer weights scaled by the current width."""
    kernel = {(1, 0): 2}
    assert values[0] == 0 and values[1] % 2
    for level in range(2, len(values).bit_length()):
        width, half = 2**level, 2**(level-1)
        differences = square_difference(width)
        stationary = {-derivative[i] % width: i for i in range(half)}
        assert len(stationary) == half
        inverse = pow(coefficient, -1, width)
        following = Counter()
        for x in range(width):
            counts = Counter((values[i]+x*i) % width for i in range(width))
            previous = Counter((values[i]+x*i) % half for i in range(half))
            if x % 2 == 0:
                i = stationary[x]
                center = values[i]+x*i
            for y in range(width):
                top = counts[y]-previous[y % half]
                expected = 0 if x % 2 else differences[(y-center)*inverse % width]
                assert top == expected
                if width == 4:
                    if (x == 0 and top > 0) or (x == 2 and top < 0):
                        following[x, y] = 2*top
                    elif x == 1 and y in (0, 2):
                        following[x, y] = 2
                elif top:
                    following[x, y] = top
            stats["top entries"] += width
        if width > 4:
            for (x, y), value in kernel.items():
                following[x, y] += value
                following[x, y+half] += value
        kernel = {key: value for key, value in following.items() if value}
        assert gcd(width, *kernel.values()) == 2
        assert half*((level-1)//2) <= len(kernel) <= 2*width*level
    return kernel


def translation_checks(values, stats):
    """One affine shift per low direction class, with a sharp size check."""
    width = len(values)
    parts = 2**((width.bit_length()-1)//2)
    for start in range(parts):
        linear = values[start+parts]-values[start]
        assert linear % parts == 0
        assert all((values[i]-values[start]-(i-start)*(linear//parts)) % width == 0
                   for i in range(start, width, parts))
        stats["translation parts"] += 1
    step = 1
    while 2*step < width:
        for i in range(width):
            second_diff = values[(i+2*step) % width]-2*values[(i+step) % width]+values[i]
            assert gcd(second_diff, width) == min(width, 2*step**2)
            stats["translation triples"] += 1
        step *= 2
    if width <= 64:
        best = 0
        for slope in range(width):
            offsets = Counter((value-slope*i) % width for i, value in enumerate(values))
            best = max(best, max(offsets.values()))
            stats["affine choices"] += width
        assert best == width//parts


def transport_checks():
    stats = Counter()
    for level in range(1, 9):
        width = 2**level
        sizes = []
        for e, target, odd in product((0, 1), (0, 37), (1, -3)):
            args = shift_data(target, e, level, odd, stats)
            values = args[0]
            translation_checks(values, stats)
            kernel = shift_kernel(*args, stats)
            sizes.append(len(kernel))
            # A delta projection proves convolution on every translated line.
            for i in range(width):
                image = [0]*width
                for (x, y), weight_numerator in kernel.items():
                    image[(y-i*x) % width] += weight_numerator
                assert image[values[i]] == width and sum(map(abs, image)) == width
                stats["directions"] += 1
            if width >= 4:
                # (1+z)^(width-3) has exactly the subsets of width-3 as exponents.
                scale = sum(1 << j for j in range(width) if j & 2 == 0)
                masks = {0: rotate(scale, 1, width), 1: scale ^ rotate(scale, 1, width), 2: scale}
                assert all(mask_row(masks, x, width) == 0 for x in range(width))
                moved = {i: rotate(mask, values[i], width) for i, mask in masks.items()}
                assert mask_row(moved, 0, width) == (1 << width)-1
                stats["lost parity"] += 1
            for power in range(level+1):
                reduced = width >> power
                assert all(value % reduced == values[i % reduced] % reduced
                           for i, value in enumerate(values))
                stats["even shift reductions"] += 1
        print("kernel", width, min(sizes), max(sizes))
    print("transport", dict(stats))


if __name__ == "__main__":
    reader_checks()
    compression_checks()
    direction_checks()
    annihilator_checks()
    coverage_checks()
    tangent_checks()
    transport_checks()
    physical_checks()
