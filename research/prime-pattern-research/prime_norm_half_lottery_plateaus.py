"""Endpoint sums, conjugate signed folds and checks on thin real sectors."""

from bisect import bisect_right
from collections import Counter
from itertools import product
from math import comb, factorial, floor, gcd, isqrt, pi, sqrt
from random import Random

import numpy as np
from flint import arb, ctx

from prime_norm_half_jump import positive
from prime_norm_half_lottery_carries import centered, two_part
from prime_norm_half_lottery_lifts import simple
from prime_norm_half_lottery_lines import direct, first, interval, second


TARGETS = (0, 13, 516, 12345)


def inverse(t, target, e, modulus):
    value = target-second(t)-e
    return simple(6, 6*e-1, -value, value % 2, modulus)


def high_root(t, target, e, size, period):
    value = inverse(t, target, e, size*period)
    return (value+size//2)//size % period


def brackets(target, e, size, y):
    """Clip the height block, then merge the two signed first-coordinate intervals."""
    bounds = interval(8, 3, e-target)
    left = max(bounds.start, size*y-size//2)
    right = min(bounds.stop-1, size*y+size//2-1)
    if left > right:
        return []
    low = second(max(left, min(0, right)))
    high = max(second(left), second(right))
    inner = interval(6, 6*e-1, e+high-target)
    outer = interval(6, 6*e-1, e+low-target)
    a, b, c, d = [(v+size//2)//size for v in
                  (outer.start, inner.start, inner.stop-1, outer.stop-1)]
    if b+1 >= c:
        return [(a, d+1)]
    return [(a, b+1), (c, d+1)]


def strip_counts(target, size, power, stats, seen):
    period = 4*size*2**power
    modulus = size*period
    domain = interval(8, 3, -target)
    full, hits = 0, set()
    for y in range((domain.start+size//2)//size, (domain.stop-1+size//2)//size+1):
        profiles = []
        row = 0
        for e in (0, 1):
            intervals = brackets(target, e, size, y)
            profiles.append(tuple(intervals))
            stats["intervals"] += len(intervals)
            for t in range(size*y-size//2, size*y+size//2):
                root = inverse(t, target, e, 2*modulus)
                r = centered(root, size)
                residue = (root-r)//size
                for left, stop in intervals:
                    count = (residue-left)//period-(residue-stop)//period
                    shift = root+size//2
                    parity = ((shift-size*left)//modulus ^ (shift-size*stop)//modulus) & 1
                    assert count % 2 == parity
                    loc = range(left+(residue-left) % period, stop, period)
                    assert len(loc) == count
                    stats["endpoints"] += 2
                    row += count
                    for x in loc:
                        v = r+size*x
                        delta = first(v, e)+second(t)-target
                        assert delta % modulus == 0
                        if not delta:
                            hits.add((v, t, e))
        full += row
        stats["odd heights"] += row % 2
        if power == 0:
            key = (size, y, tuple(profiles), target % modulus, row)
            actual = sum((t+size//2)//size == y for v, t, e in hits) % 2
            old = seen.setdefault(key, (target, actual))
            if old[1] != actual:
                stats["opposite rows"] += 1
                if stats["opposite rows"] == 1:
                    print("row pair", key, old, (target, actual))
    return full, hits


def endpoint_checks():
    rng, seen = Random(174), {}
    targets = set(range(64)) | {516} | set(range(65, 4096, 197))
    for i in range(24):
        targets.add(first(rng.randint(-96, 96), i % 2)+second(rng.randint(-96, 96)))
    reference = positive(96*max(targets)+31)
    truth = {}
    for target in sorted(targets):
        truth[target] = {(v, t, e) for e in (0, 1) for v, t, _ in direct(e, target, 1, 1)}
        assert len(truth[target]) == reference[96*target+31]
    print("targets", len(targets), "sites", sum(map(len, truth.values())))
    for h in range(1, 6):
        stats = Counter()
        counts, errors = [], []
        for power in (0, 1, 2, 5):
            survivors = wrong = 0
            for target, expected in truth.items():
                total, hits = strip_counts(target, 2**h, power, stats, seen)
                assert hits == expected
                survivors += total
                wrong += (total-len(hits)) % 2
            counts.append(survivors)
            errors.append(wrong)
        print("endpoints", h, counts, errors, dict(stats))
    tests = Counter()
    for width in (4, 8, 16, 32):
        for value in range(width):
            for low in (-2*width-3, -1, 0, 7):
                for length in (0, 1, width-1, width, width+3, 5*width+1):
                    high = low+length
                    count = (value-low)//width-(value-high)//width
                    assert count == sum(x % width == value for x in range(low, high))
                    tests["wraps"] += 1
    print("intervals", dict(tests))


def curvature_checks():
    stats = Counter()
    for h, target in product((6, 7, 8, 10), TARGETS):
        size = 2**h
        period = 4*size**2
        joint = {}
        for e in (0, 1):
            samples = {}
            for s in range(-size//2, size//2):
                value = inverse(s, target, e, size*period)
                base = (value+size//2)//size % period
                slope = (high_root(s+size, target, e, size, period)-base) % period
                p = 12*value+6*e-1
                unit = pow(p, -1, size)
                assert (slope+(16*s+3)*unit) % size == 0
                curvature = -(4+3*slope*slope)*unit % size
                assert samples.setdefault(slope % size, curvature) == curvature
                for y in (-19, -2, 0, 1, 2, 7, 38):
                    answer = high_root(s+size*y, target, e, size, period)
                    prediction = base+slope*y+4*size*curvature*(y*(y-1)//2)
                    assert (answer-prediction) % period == 0
                    stats["higher lifts"] += 1
            assert len(samples) == size//4
            origin = min(samples)
            vals = [samples[j] for j in range(origin, size, 4)]
            for step_bits in range(h-3):
                step = 2**step_bits
                for i in range(len(vals)-2*step):
                    diff = vals[i+2*step]-2*vals[i+step]+vals[i]
                    assert gcd(diff, size) == min(size, 32*step**2)
                    stats["second differences"] += 1
            for extra in range(1, h+1):
                parts = 2**max(0, (extra-4)//2)
                for start in range(parts):
                    delta = vals[start+parts]-vals[start]
                    assert delta % (4*parts) == 0
                    assert all((vals[i]-vals[start]-(i-start)*(delta//parts)) % 2**extra == 0
                               for i in range(start, len(vals), parts))
                    stats["shears"] += 1
            joint.update(samples)
        assert all((v-joint[1]*u) % 8 == 0 for u, v in joint.items())
        assert not any(all((v-a*u-b) % 16 == 0 for u, v in joint.items())
                       for a, b in product(range(16), repeat=2))
        stats["joint fits"] += 1
    print("curvature", dict(stats))


def mixed_checks():
    modulus = 2**120
    stats = Counter()
    for target, e, s, d, step in product((0, 1, 13, 516), (0, 1), (-5, 0, 22),
                                         (1, 2, 7, -8, 2**17), (1, -2, 7, -16, 2**23)):
        def p(x):
            return 12*inverse(x, target, e, modulus)+6*e-1

        def curvature_ratio(x):
            value = (pow(p(x)*pow(p(x+d), -1, modulus), 3, modulus)-1) % modulus
            assert two_part(value) == 4*two_part(d)
            return value//(4*two_part(d))

        mixed = p(s+d+step)-p(s+d)-p(s+step)+p(s)
        assert two_part(mixed) == 16*two_part(d)*two_part(step)
        ratio_step = curvature_ratio(s+step)-curvature_ratio(s)
        assert two_part(ratio_step) == 8*two_part(step)
        stats["mixed and ratios"] += 1
    print("secants", dict(stats))


def positions(target, size, width):
    """Independent inverse lookup by complete permutation at the largest width."""
    modulus = size*width
    v = np.arange(modulus, dtype=np.int64)
    t = v-size//2
    arrays = []
    for e in (0, 1):
        lookup = np.empty(modulus, dtype=np.int64)
        lookup[first(v, e) % modulus] = v
        roots = lookup[(target-second(t)) % modulus]
        arrays.append(((roots+size//2)//size % width).reshape(width, size))
    return arrays


def histogram(values, width):
    result = np.empty((width, width), dtype=np.int16)
    rows = min(width, 128)
    offset = np.arange(rows, dtype=np.int64)[:, None]*width
    for start in range(0, width, rows):
        indices = (values[start:start+rows] % width+offset).ravel()
        counts = np.bincount(indices, minlength=rows*width)
        result[start:start+rows] = counts.reshape(rows, width)
    return result


def edge_checks(target, size, width, roots, stats):
    delta = 1 if size % 3 == 1 else -1
    step = delta*pow(3, -1, width) % width
    r = np.array([centered(inverse(s, target, 0, size), size) for s in range(-size//2, size//2)])
    other = -r+(delta*size-1)//3
    short = (other >= -size//2) & (other < size//2)
    x0, x1 = roots
    displacements = np.where(short, -step, 2*step)
    assert np.all((x0+x1-displacements) % width == 0)
    a, b = x0[:, short], x0[:, ~short]
    edges = np.concatenate((a, -a-step, b-2*step, b-step, -b, -b+step), axis=1)
    paths = histogram(edges, width)
    cells = histogram(np.concatenate((x0, -x0, x1, -x1), axis=1), width)
    assert np.array_equal(cells % 2, (paths+np.roll(paths, step, axis=1)) % 2)
    assert int(paths.sum()) == width*(2*size+2*b.shape[1])
    stats["edges"] += width**2
    return cells


def plane_checks():
    for h in range(2, 7):
        size, stats = 2**h, Counter()
        live = [0]*4
        single = [0]*4
        for target in TARGETS:
            top = 32*size
            left, right = positions(target, size, top)
            previous = None
            for q in range(4):
                width = 4*size*2**q
                roots = (left[:width] % width, right[:width] % width)
                cells = histogram(np.concatenate((*roots, -roots[0], -roots[1]), axis=1), width)
                assert int(cells.sum()) == width*4*size
                assert cells.max() < 128
                neighbor = np.roll(cells, -4, axis=0)
                if q == 0:
                    assert np.array_equal(cells, edge_checks(target, size, width, roots, stats))
                    pairs = int((cells*(cells-1)).sum())
                    lagged = int((cells*neighbor).sum())
                assert int((cells*(cells-1)).sum()) == pairs
                assert int((cells*neighbor).sum()) == lagged
                changes = int(((cells == 1) & (neighbor == 0)).sum())
                assert changes >= width*4*size-pairs-lagged
                stats["isolated"] += changes
                del neighbor
                live[q] += int((cells % 2).sum())
                single[q] += int((cells == 1).sum())
                if previous is not None:
                    half = width//2
                    child = cells[:half, :half]
                    partner = cells[:half, half:]
                    assert np.array_equal(child+partner, previous)
                    assert np.array_equal(cells[half:, half:], child)
                    assert np.array_equal(cells[half:, :half], partner)
                    stats["child bits"] += previous.size
                    stats["child corrections"] += int((child % 2).sum())
                previous = cells
        print("planes", h, live, single, dict(stats))


def profile_checks():
    stats = Counter()
    for radius, size, e in product((8, 16, 32), (4, 8), (0, 1)):
        count = radius**2
        start = 3*count*size**2
        step = size**2//8
        changes = set()
        thresholds = []
        for x in range(1, radius+1):
            a = first(size*x-size//2, e)
            starts = [(a+second(size*y-size//2)-start+step-1)//step for y in range(1, radius+1)]
            thresholds.append(starts)
            changes.update(u for u in starts if 0 < u < count)
        profiles = []
        for i in range(count):
            row = []
            for x, cuts in enumerate(thresholds, 1):
                upper = interval(8, 3, first(size*x-size//2, e)-start-i*step).stop-1
                observed = max(0, (upper+size//2)//size)
                assert observed == bisect_right(cuts, i)
                row.append(observed)
            profiles.append(tuple(row))
        stats["anchors"] += count
        assert len(set(profiles)) == len(changes)+1
        for bits in (0, 2, 4, 8):
            repeats = Counter((row, i % 2**bits) for i, row in enumerate(profiles))
            stats["ambiguous "+str(bits)] += sum(n for n in repeats.values() if n > 1)
        for probes in (1, 3, 7):
            answers = {row[:probes] for row in profiles}
            assert len(answers) <= 1+sum(0 < n < count for col in thresholds[:probes] for n in col)
            stats["menus"] += 1
        # A fixed-depth decision tree of adaptive binary endpoint comparisons.
        intervals = [(0, count)]
        for depth in range(1, 7):
            updated = []
            for low, stop in intervals:
                remaining = [j for j in changes if low < j < stop]
                if remaining:
                    middle = min(remaining, key=lambda j: abs(2*j-low-stop))
                    updated.extend(((low, middle), (middle, stop)))
                else:
                    updated.append((low, stop))
            assert len(updated) <= min(2**depth, len(changes)+1)
            assert all(profiles[a] != profiles[b] for (a, _), (b, _) in zip(updated, updated[1:]))
            assert sum(v-u for u, v in updated) == count
            intervals = updated
            stats["adaptive levels"] += 1
    print("profiles", dict(stats))


def on_annulus(norm, size, x, y):
    """Exact |sqrt(6x²+8y²)-sqrt(norm/(96M²))| <= 3/64."""
    scale = 96*size**2
    point = scale*(6*x*x+8*y*y)
    return (4096*(norm+point)-9*scale)**2 <= 4*4096**2*norm*point


def direct_cell(target, size, x, y, width):
    count = 0
    for e, sign in product((0, 1), (1, -1)):
        for t in range(size*y-size//2, size*y+size//2):
            root = inverse(t, target, e, size)
            v = sign*x*size+centered(root, size)
            count += (first(v, e)+second(t)-target) % (size*width) == 0
    return count


def real_bins(target, size, radius, stats):
    """All signed high cells, with both branches sharing a coordinate counted once."""
    scale = 96*size**2
    norm = 96*target+31
    domain = interval(8, 3, -target)
    assert -radius*size <= domain.start and domain.stop <= radius*size
    cells = set()
    for y in range(-radius, radius+1):
        for e in (0, 1):
            for low, stop in brackets(target, e, size, y):
                for x in range(low, stop):
                    point = scale*(6*x*x+8*y*y)
                    assert (norm+point-25*scale)**2 <= 4*norm*point
                    cells.add((x, y))
    stats["real bins"] += len(cells)
    return cells


def repeated_heights(bins, period):
    # Allow either reflection and even independent half-period shifts.
    half = period//2
    first_height = {}
    repeated = set()
    for x, y in bins:
        key = (min(x % half, -x % half), y % half)
        previous = first_height.setdefault(key, y)
        if previous != y:
            repeated.update((previous, y))
    return repeated


def arc_checks():
    stats = Counter()
    for h in (2, 3, 4, 5):
        size = 2**h
        for radius, offset in product((128, 512, 2048), (0, 23)):
            target = (7*radius*size//4)**2+offset
            norm = 96*target+31
            bins = real_bins(target, size, radius, stats)
            left, right = positions(target, size, 32*size)
            for power in (0, 1, 3):
                width = 4*size*2**power
                repeated = repeated_heights(bins, width)
                roots = left[:width], right[:width]
                cells = histogram(np.concatenate((*roots, -roots[0], -roots[1]), axis=1), width)
                groups = Counter()
                survivors = 0
                for y in range(-radius, radius+1):
                    remainder = norm//(96*size**2)-8*y*y
                    if remainder < 0:
                        continue
                    x0 = isqrt(remainder//6)
                    for x in (x0, x0+1):
                        total = 6*x*x+8*y*y
                        if 64*6*x*x <= 49*total or not on_annulus(norm, size, x, y):
                            continue
                        narrow = 512**2*6*x*x > 511**2*total
                        intervals = [(-x, 1-x), (x, x+1)]
                        stable = True
                        for j in range(5 if narrow else 1):
                            if not all(brackets(target, e, size, y+j) == intervals for e in (0, 1)):
                                stable = False
                                break
                        if not stable:
                            stats["boundary exceptions at "+str(size)] += 1
                            assert size < 32 or radius < 512
                            continue
                        count = direct_cell(target, size, x, y, width)
                        assert count == cells[y % width, x % width]
                        assert (x, y) in bins and (-x, y) in bins
                        groups[x % width, y % width] += 1
                        survivors += count % 2
                        stats["unique odd"] += count % 2 and y not in repeated
                        stats["sector"] += 1
                        if narrow:
                            stats["narrow"] += 1
                            after = direct_cell(target, size, x, y+4, width)
                            assert after == cells[(y+4) % width, x % width]
                            if count == 1 and after == 0:
                                stats["changes"] += 1
                                stats["unique changes"] += repeated.isdisjoint(range(y, y+5))
                distinct = sum(int(cells[y, x] % 2)*(n % 2) for (x, y), n in groups.items())
                pairs = sum(n*(n-1) for n in groups.values())
                assert 0 <= survivors-distinct <= pairs
                stats["odd"] += survivors
                stats["after grouping"] += distinct
                stats["ordered repeats"] += pairs
    print("arcs", dict(stats))


def bump(z):
    t = np.maximum(4-4*np.abs(z), 0)
    total = sum((-1)**j*comb(8, j)*np.maximum(t-j, 0)**7 for j in range(4))
    return 4*total/factorial(7)


def angle_weight(cosine, sine, diagonal):
    if diagonal:
        u = (cosine+sine)/sqrt(2)
        return (u-.75)*(1+u)**4
    return (cosine-7/8)*((1+cosine)/2)**9


def wave_check(radius, r, mask, diagonal):
    period = len(mask)
    dx, dy = (-.5-1/48, -.5+3/64) if diagonal else (0, 0)
    indices = np.arange(-radius, radius+1)
    x, y = np.meshgrid(indices, indices)
    a, b = sqrt(6)*(x+dx), sqrt(8)*(y+dy)
    norms = np.hypot(a, b)
    near = np.abs(norms-r) < 1
    t = norms[near]
    angles = angle_weight(a[near]/t, b[near]/t, diagonal)
    observed = np.sum(mask[y[near] % period, x[near] % period]*np.sqrt(radius/t)*angles*bump(t-r))
    frequencies = np.arange(-18*period, 18*period+1)
    i, j = np.meshgrid(frequencies, frequencies)
    fx, fy = i/(period*sqrt(6)), j/(period*sqrt(8))
    norms = np.hypot(fx, fy)
    keep = (norms > 0) & (norms <= 6)
    rho = norms[keep]
    cos, sin = fx[keep]/rho, fy[keep]/rho
    coeff = np.fft.ifft2(mask)[j[keep] % period, i[keep] % period]
    coeff *= np.exp(2j*pi*(i[keep]*dx+j[keep]*dy)/period)
    phase = np.exp(1j*(pi/4-2*pi*r*rho))
    waves = phase*angle_weight(cos, sin, diagonal)+phase.conj()*angle_weight(-cos, -sin, diagonal)
    leading = np.sum(coeff*waves*np.sqrt(radius/rho)*np.sinc(rho/4)**8)/sqrt(48)
    angular_mean = 7/32 if diagonal else comb(18, 9)/(4**9*40)
    mean = 2*pi/sqrt(48)*angular_mean*sqrt(radius*r)*mask.mean()
    assert abs(leading.imag) < 1e-8
    return abs(observed-mean-leading.real)


def wave_checks():
    stats = Counter()
    left, right = positions(13, 2, 8)
    folded = histogram(np.concatenate((left, right, -left, -right), axis=1), 8) % 2
    masks = [np.ones((1, 1)), np.triu(np.ones((4, 4))), folded]
    worst = 0
    for radius, ratio, mask, diagonal in product((96, 192), (1.75, 1.8125), masks, (False, True)):
        error = wave_check(radius, ratio*radius, mask, diagonal)
        worst = max(worst, error)
        stats["radial sums"] += 1
    for n, divisor, scale in ((9, 40, 2**8), (1023, 1024, 2**16)):
        assert comb(2*n, n)*scale > 4**n*divisor
    base = [comb(8, j) for j in range(9)]
    coeffs = [2*((base[j-1] if j else 0)+(base[j+1] if j < 8 else 0))-3*base[j]
              for j in range(9)]
    assert min(coeffs) >= 0 and sum(coeffs)+4 == 4*64 and coeffs[4] == 14
    frequencies = Counter()
    for u, v in product(range(-32, 33), range(-37, 38)):
        index = 4*u*u+3*v*v
        if 0 < index <= 4096:
            frequencies[index] += 1
    divisor_sums = [0]*4097
    for d in range(1, 4097):
        sign = (0, 1, -1)[d % 3]
        for n in range(d, 4097, d):
            divisor_sums[n] += sign
    total = 0
    for n in range(1, 4097):
        assert frequencies[n] <= 6*divisor_sums[n]
        convolution = sum(divisor_sums[d]*divisor_sums[n//d]*(1 if d*d == n else 2)
                          for d in range(1, isqrt(n)+1) if n % d == 0)
        assert divisor_sums[n]**2 <= convolution
        total += divisor_sums[n]
        assert total <= n
        stats["norm bounds"] += 1
    print("waves", dict(stats), "largest absolute difference", worst)


def physical():
    k = 166_096_420
    log_cutoff = arb(2**22+1).log()
    product_bound = arb("1.782")*log_cutoff*(1+1/(2*log_cutoff**2))
    for b, end in ((110_730_997, 27_682_599), (166_096_015, 90)):
        h = (b+3)//2
        radius = k-h-21
        width = h+2
        assert 2*k-63-b == 2*radius-18
        assert radius-width-2*end == 199
        assert radius-2*width <= -105
        for power in (0, end):
            log_ratio = radius-width-power+1
            lower = radius-power-27
            assert 20+2*log_ratio <= lower-56
            assert -23+log_ratio+radius/2 <= lower-47
            assert 25+(log_ratio+radius)/2 <= lower-100
        assert radius-end-27 == 83_048_273
        assert radius-(end-26)-27 == 83_048_299
        assert 100+1+26+1-199 < -65
        assert 1+4*radius < 2**29
        print("physical", b, h, radius, end, "last log count", radius-end-27)
        for menu in (radius+132, (3*radius+1)//2+40+1_000_000):
            remaining = 2*radius-18-20_000_000-8_388_631-1-menu-66
            ceiling = 2*product_bound/(remaining*arb(2).log())+arb(2)**(-65)
            assert remaining > 184 and ceiling < arb("0.00001")
            proposals = (arb(1)/(2*ceiling)).ceil().unique_fmpz()
            print("selection", menu, remaining, ceiling, proposals)
    assert 18*1728 < 2**15 and 57-125 == -68
    assert 2*(2/9-9/73)/63 > 1/320


if __name__ == "__main__":
    endpoint_checks()
    curvature_checks()
    mixed_checks()
    plane_checks()
    profile_checks()
    arc_checks()
    wave_checks()
    with ctx.workprec(128):
        physical()
