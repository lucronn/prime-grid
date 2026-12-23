"""Corner counts, cubic carry words and shared Euclidean moment calculations."""

from array import array
from collections import Counter
from functools import cache
from itertools import islice, product
from math import log
from time import process_time_ns

import numpy as np

from pell import floor_sum
from prime_norm_half_lottery_lifts import rotation
from prime_norm_half_lottery_orbits import inverse, second
from prime_norm_half_lottery_pool import order
from prime_norm_half_lottery_sines import cubic, prescribed, table
from prime_norm_half_lottery_toggles import calibrate, direct, packed, third_word


def pairs(bits):
    odd = 0
    total = 0
    for i, bit in enumerate(bits):
        if i % 2:
            odd ^= bit
        else:
            total ^= odd & bit
    return total


def orbit(j, roots):
    size = 1 << j
    modulus = 4*size
    third = pow(3, -1, modulus)
    horizontal = 5*third % modulus, -51, 576, -2304
    vertical = -21, -327, -1728, -3072
    v = int(roots[-third % modulus])
    t = 0
    us, vs, states = [], [], []
    for _ in range(size):
        states.append(((v ^ t)//size) % 2)
        assert v % size == roots[(-third-second(t % size)) % modulus] % size
        us.append(cubic(horizontal, v % size)//size % 2)
        vs.append(cubic(vertical, t % size)//size % 2)
        v = cubic(horizontal, v) % modulus
        t = cubic(vertical, t) % modulus
    return np.array([us, vs, states], dtype=np.uint8)


def relative_phase(u, v):
    return np.array([pairs(u ^ np.roll(v, -b)) for b in range(len(v))], dtype=np.uint8)


def orbit_tests():
    stats = Counter()
    old_phase = None
    old = None
    for h in range(2, 16):
        size = 1 << h
        half = size//2
        modulus = 4*size
        roots = table(modulus)
        third = pow(3, -1, modulus)
        values = roots[(-third-second(np.arange(size))) % modulus]
        u, v, x = orbit(h, roots)
        delta = u ^ v
        assert np.array_equal(delta, x ^ np.roll(x, -1))
        assert pairs(delta) == x[0] ^ (x[::2].sum().item() % 2) ^ (int(x.sum())//2 % 2)
        positive = int((values//(2*size)).sum() % 2)
        assert positive == x[0] ^ pairs(delta)
        stats["transitions"] += size
        if h <= 9:
            phases = relative_phase(u, v)
            if h >= 3:
                assert order(packed(phases), size) == 3
                assert all(order(packed(phases[r::2]), half) == 1 for r in (0, 1))
                gain = 1 ^ ((np.arange(half) % 2 == 0)*old[2][0])
                assert np.array_equal(phases[:half] ^ phases[half:], old_phase ^ gain)
                stats["relative folds"] += half
            old_phase = phases
            stats["relative phases"] += size
        if old is not None:
            old_u, old_v, lower, lower_p = old
            assert np.array_equal(u[:half] ^ u[half:], old_u)
            assert np.array_equal(v[:half] ^ v[half:], old_v)
            assert np.array_equal(x[:half] ^ x[half:], 1 ^ lower)
            first, last = delta[:half], delta[half:]
            mixed = (int(first[1::2].sum())*int(last[::2].sum())) % 2
            mixed ^= pairs(first) ^ pairs(last) ^ pairs(first ^ last)
            assert mixed == pairs(delta) ^ pairs(old_u ^ old_v)
            centered = np.arange(-half, half)
            lifted = roots[(-third-second(centered)) % modulus]
            reference = int((lifted//(2*size)).sum() % 2)
            assert reference == 1 ^ positive ^ lower_p
            assert reference == x[0] ^ pairs(u ^ np.roll(v, -half))
            assert reference == int((x[:half] & x[half:]).sum() % 2)
            corner = np.count_nonzero((values[:half] % (4*half)) >= 3*half)
            assert reference == corner % 2
            inverse_g = np.empty(4*half, dtype=np.int64)
            full_grid = np.arange(4*half)
            inverse_g[second(full_grid) % (4*half)] = full_grid
            negative_v = np.arange(-half, 0)
            paired_t = inverse_g[(-third-6*negative_v**2+negative_v) % (4*half)]
            assert corner == np.count_nonzero(paired_t < half)
            if h >= 5 and h % 2:
                assert reference == calibrate(h, prescribed(h), Counter())[0][0]
            stats["corner comparisons"] += 1
            stats["fold bits"] += half
        old = u, v, x, positive
    print("cubic walks", dict(stats))


# A binary vector holds M_ij for i+j<=5 and j>0. The pure clock entries are known.
INDICES = [(i, j) for j in range(1, 6) for i in range(6-j)]
POSITIONS = {pair: bit for bit, pair in enumerate(INDICES)}
PURE = [(i, 0) for i in range(6)]


def choose(n, j):
    return int(n & j == j)


@cache
def raw(k, y):
    return sum((choose(k, i) & choose(y, j)) << bit
               for bit, (i, j) in enumerate(INDICES))


def subscripts(n):
    return [i for i in range(n+1) if choose(n, i)]


def lookup(columns):
    values = array("H", [0])
    for column in columns:
        values.extend(array("H", (x ^ column for x in values[:])))
    return values


@cache
def transform(q, p, sign):
    """Newton columns for y -> q*k + p + sign*y, including reciprocal transpose."""
    columns = {}
    for a, b in INDICES+PURE:
        coefficient = 0
        for k in subscripts(a):
            for y in subscripts(b):
                coefficient ^= raw(k, (q*k+p+sign*y) % 8)
        columns[a, b] = coefficient
    child = [columns[j-1, i+1] for i, j in INDICES]
    boundary = array("H")
    for n, r in product(range(8), repeat=2):
        state = 0
        for (a, b), column in columns.items():
            if choose(n, a+1) and choose(r, b):
                state ^= column
        boundary.append(state)
    return lookup(child[:8]), lookup(child[8:]), boundary


def moment_rows(n, a, offsets, stats, slope_shifts=None):
    """One centered Euclidean descent shared across slopes congruent modulo n."""
    steps = []
    while n:
        q, r = divmod(a, n)
        sign = 1
        if 2*r > n:
            q += 1
            sign = -1
            r = n-r
        shifts = []
        children = []
        for b in offsets:
            p, s = divmod(b, n)
            shifts.append(p % 8)
            if sign == -1:
                s = n-1-s
            children.append(n-s+r-1)
        steps.append((q % 8, sign, (n % 8)*8+r % 8, shifts))
        n, a, offsets = r, n, children
    stats["slopes"] += 1
    stats["levels"] += len(steps)
    stats["divisions"] += len(steps)*(1+len(offsets))
    stats["states"] += len(steps)*len(offsets)
    states = [0]*len(offsets)
    for level in reversed(range(len(steps))):
        q, sign, index, shifts = steps[level]
        for i, p in enumerate(shifts):
            extra = slope_shifts[i] if level == 0 and slope_shifts else 0
            low, high, boundary = transform((q+extra) % 8, p, sign)
            state = states[i]
            states[i] = low[state & 255] ^ high[state >> 8] ^ boundary[index]
    return states


def weighted(state, clock):
    """Moments 2..5 after adding 1+(3+4*clock)*k² over a length divisible by 8."""
    def m(i, j):
        return (state >> POSITIONS[i, j]) & 1

    a2 = m(0, 2) ^ m(0, 1) ^ m(1, 1)
    a3 = m(0, 3) ^ m(0, 2) ^ m(1, 2)
    a4 = m(0, 4) ^ m(0, 3) ^ m(1, 3)
    a5 = m(0, 5) ^ m(0, 4) ^ m(1, 4) ^ m(2, 1) ^ m(3, 1) ^ ((1-clock) & m(1, 1))
    return a2, a3, a4, a5


def moment_tests():
    stats = Counter()
    for n in range(1, 16):
        for slope in range(-n-1, 2*n+2):
            for b in range(-n-1, 2*n+2):
                state, = moment_rows(n, slope, [b], stats)
                actual = 0
                for k in range(n):
                    actual ^= raw(k % 8, ((slope*k+b)//n) % 8)
                assert state == actual, (n, slope, b, state, actual)
                if n % 8 == 0:
                    for clock in (0, 1):
                        y = [(slope*k+b)//n+1+(3+4*clock)*k*k for k in range(n)]
                        expected = tuple(sum(choose(v, j) for v in y) % 2 for j in range(2, 6))
                        assert weighted(state, clock) == expected
                        stats["weighted bits"] += 4
    groups = [transform(q, p, s) for q, p, s in product(range(8), range(8), (-1, 1))]
    print("binary states", dict(stats), "table payload", sum(len(t)*t.itemsize for g in groups for t in g))


def floor_parity(count, modulus, slope, intercept, stats):
    """The Euclidean divisions of pell.floor_sum, retaining only the parity."""
    if stats is None:
        return floor_sum(count, modulus, slope, intercept) % 2
    stats["calls"] += 1
    value = 0
    while count:
        q, slope = divmod(slope, modulus)
        p, intercept = divmod(intercept, modulus)
        value ^= (q & (count >> 1) & 1) ^ (p & count & 1)
        count, intercept = divmod(slope*count+intercept, modulus)
        stats["levels"] += 1
        stats["divisions"] += 3
        slope, modulus = modulus, slope
    return value


def ordinary(step, a, b, shift, stats):
    def floor(scale, offset):
        return floor_parity(step, scale*step, a, b+offset, stats)

    a2 = floor(2, step)
    a4 = floor(4, step)
    a3 = a4 ^ floor(4, 2*step)
    a5 = 0
    for i in range(4, 8):
        a5 ^= floor(8, -i*step)
    b2 = b3 = 0
    if shift is not None:
        b2 = a2 ^ floor(2, shift+step)
        b3 = a3 ^ floor(4, shift+3*step) ^ floor(4, shift+2*step)
    return a2, a3, a4, a5, b2, b3


def concatenated(step, a, b, shift, stats):
    def calls(offset):
        linear = (offset+(a-1)//2) % 2
        half = floor_parity(step, 2*step, a, offset, stats)
        twice = floor_parity(2*step, 4*step, a, offset, stats)
        return linear, half, twice

    linear, half, twice = calls(b)
    quarter = floor_parity(step, 4*step, a, b, stats)
    long = floor_parity(4*step, 8*step, a, b, stats)
    a2 = linear ^ half
    a3 = linear ^ twice
    a4 = a2 ^ quarter ^ twice
    a5 = long ^ (half if a % 8 == 3 else linear)
    b2 = b3 = 0
    if shift is not None:
        other, single, double = calls(b+shift)
        b2 = a2 ^ other ^ single
        b3 = a3 ^ single ^ double
    return a2, a3, a4, a5, b2, b3


def paired_lifts(h, target, stats, verify=False):
    """Move one rotated point to its canonical row and generate the other row."""
    step = 1 << (h//2)
    width = 2*step
    size = step*width
    for v, t in islice(rotation(target, width), step//2):
        z, u = divmod(v+size//2, step)
        origin, r = divmod(t+size//2, step)
        slope = -(16*t+3)*pow(12*v-1, -1, 16*width) % (16*width)
        bend = 3+4*(t % 2)
        b = (z-slope*origin+width*bend*(origin % 8)**2) % (8*width)
        p = (12*(u % 32+(step % 32)*(b % 32)-(size//2) % 32)-1) % 32
        correction = (4*(origin % 2)+3*(slope % 8)*((z-b) % 8))*pow(p, -1, 8) % 8
        slope = (slope+4*step*correction) % (16*width)
        direction = 1 if r < step//2 else -1
        signed = direction*step
        w = slope
        for _ in range(2):
            w = (slope-signed*((3*(w % 32)**2+4)*pow(p, -1, 32) % 32)) % (16*width)
        carry, other_u = divmod(u+signed*w//2, step)
        other_b = (b+carry) % (8*width)
        other_p = (p+6*(signed % 16)*(w % 16)) % 16
        adjustment = (8+6*(slope % 16)*(w % 16))*pow(other_p, -1, 16) % 16
        other_slope = (slope-signed*adjustment) % (8*width)
        assert (slope-other_slope) % (2*width) == width
        rows = [(r, u, b, slope % (8*width)), (r+signed//2, other_u, other_b, other_slope)]
        if verify:
            for low_t, low_v, offset, a in rows:
                t0 = low_t-size//2
                root = inverse(t0, target, 0, 8*size)
                assert (root+size//2) % (8*size) == low_v+step*offset
                assert (a*(12*root-1)+16*t0+3) % (8*width) == 0
                stats["root comparisons"] += 1
        stats["forward" if direction == 1 else "backward"] += 1
        yield rows


def shared_pair(rows, step, stats):
    width = 2*step
    total = [0]*6
    residues = []
    slopes = []
    clock = rows[0][0] % 2
    for r, low, offset, slope in rows:
        assert r % 2 == clock
        residues.append(offset)
        slopes.append(slope//width)
        if clock:
            gate = 1+((2*step*width-1)//3-low)//step
            residues.append(offset+width-gate)
            slopes.append(slope//width)
    states = moment_rows(width, rows[0][3] % width, residues, stats, slopes)
    for i in range(0, len(states), 1+clock):
        main = weighted(states[i], clock)
        for k, bit in enumerate(main):
            total[k] ^= bit
        if clock:
            other = weighted(states[i+1], clock)
            total[4] ^= main[0] ^ other[0]
            total[5] ^= main[1] ^ other[1] ^ other[0]
    return tuple(total)


def floors_pair(rows, step, method, stats):
    width = 2*step
    total = [0]*6
    for r, low, offset, slope in rows:
        gate = 1+((2*step*width-1)//3-low)//step
        for parity in (0, 1):
            base = offset+parity*(slope+width*(3+4*(r % 2)))
            a = slope+2*width*(1-parity)
            shift = (base+width-gate)//2-base//2 if r % 2 else None
            values = method(step, a, base//2, shift, stats)
            for i, bit in enumerate(values):
                total[i] ^= bit
    return tuple(total)


def shared_calibration(h, target, stats, controls=None):
    """Stream the six moments on an odd depth, retaining only one pair at a time."""
    assert h >= 5 and h % 2 and target % 2
    step = 1 << (h//2)
    total = [0]*6
    census = set() if controls else None
    for rows in paired_lifts(h, target, stats, controls is not None and h <= 15):
        contribution = shared_pair(rows, step, stats)
        if controls:
            census.add(rows[0][3] % (2*step))
            assert contribution == floors_pair(rows, step, ordinary, controls[0])
            assert contribution == floors_pair(rows, step, concatenated, controls[1])
        for i, bit in enumerate(contribution):
            total[i] ^= bit
    if controls:
        assert census == set(range(3, 2*step, 4))
    return tuple(total)


def panel_tests():
    stats, previous, combined = Counter(), Counter(), Counter()
    baseline, literal = Counter(), Counter()
    for h in range(5, 24, 2):
        physical = prescribed(h)
        if h <= 9:
            targets = range(1, 1 << h, 4)
        elif h <= 15:
            targets = (physical, 1, 5, -7, 13, physical+4)
        else:
            targets = (physical,)
        for target in targets:
            before = stats.copy(), previous.copy(), combined.copy()
            computed = shared_calibration(h, target, stats, (previous, combined))
            expected, _ = calibrate(h, target, baseline)
            assert computed == expected
            if h <= 15:
                reference, _ = direct(h, target, literal)
                assert computed == reference
                assert np.array_equal(third_word(computed), third_word(reference))
            stats["targets"] += 1
            if target == physical:
                costs = [counts["divisions"]-start["divisions"]
                         for counts, start in zip((stats, previous, combined), before)]
                print("calibration", h, "".join(map(str, third_word(computed)[:4])), costs)
    assert previous["calls"] == 17*baseline["prefixes"]
    assert combined["calls"] == 10*baseline["prefixes"]
    assert 2*stats["slopes"] == baseline["prefixes"]
    print("shared", dict(stats), "literal", dict(literal))
    print("ordinary", dict(previous), "concatenated", dict(combined))



def work_tests():
    count = 0
    for bits in range(3, 15):
        width = 1 << bits
        levels = 0
        tails = Counter()
        for a in range(3, width, 4):
            n = width
            previous, current = 0, 1
            r = a
            while True:
                levels += 1
                if 2*r > n:
                    r = n-r
                    current = previous-current
                if not r:
                    break
                assert previous == 0 or abs(previous) < abs(current)
                assert (current*a-r) % width == 0
                assert abs(previous*r-current*n) == width
                assert r*abs(current) <= width*r//(n-r)
                for exponent in range(4, bits+1):
                    if n >= r << exponent:
                        tails[exponent] += 1
                q, s = divmod(n, r)
                n, r = r, s
                previous, current = current, previous-q*current
            count += 1
        for e, total in tails.items():
            assert total*((1 << e)-1) <= width*(1+log(width))
        assert levels >= (width//4)*(1+.18*bits)
    print("continued fractions", count)
    for h in (110_730_997, 166_096_015):
        d = h//2
        assert (d+1)*18//100 > 9_000_000
        assert (d+2)*22 < 2**31
        assert 18_109_703*10**18 < 2**100 < 2**(min(d-1, 101))
        print("minimum average levels", h, 1+(d+1)*18//100, "pair count exponent", d-1)


def timing_test():
    h = 23
    step = 1 << (h//2)
    target = prescribed(h)
    stats = Counter()
    transform.cache_clear()
    start = process_time_ns()
    for q, p, sign in product(range(8), range(8), (-1, 1)):
        transform(q, p, sign)
    print("all table builds ms", (process_time_ns()-start)/1e6)
    start = process_time_ns()
    rows = list(paired_lifts(h, target, stats))
    print("common preparation ms", (process_time_ns()-start)/1e6)
    expected = shared_calibration(h, target, Counter())
    for method in (ordinary, concatenated, shared_pair):
        times = []
        for _ in range(3):
            total = [0]*6
            start = process_time_ns()
            for pair in rows:
                if method == shared_pair:
                    values = shared_pair(pair, step, stats)
                else:
                    values = floors_pair(pair, step, method, None)
                for i, bit in enumerate(values):
                    total[i] ^= bit
            times.append((process_time_ns()-start)/1e6)
            assert tuple(total) == expected
        print(method.__name__, "CPU ms", times)



def segment_tests():
    examples = (("01000", "01110"), ("00010", "00100"))
    for expected, example in enumerate(examples):
        x, z = [np.array(list(map(int, row)), dtype=np.uint8) for row in example]
        assert (1 ^ x ^ z).tolist() == [1, 1, 0, 0, 1]
        assert not (x[0] or x[-1] or z[0] or z[-1])
        for row in (x, z):
            change = row[1:] ^ row[:-1]
            assert int(change[::2].sum()) == int(change[1::2].sum()) == 1
        assert pairs(x[1:] ^ x[:-1]) == 0
        assert pairs(z[1:] ^ z[:-1]) == expected
    for h in (110_730_997, 166_096_015):
        for length, d, u in ((5, h//32, h//1024), (2049, 100, 2)):
            q = 1 << (2*length).bit_length()
            n = h-d+1
            v = 1+4*(length-1)-(length-1).bit_count()
            bound = q*(d+3)+v+u-d-3
            exponent = (n-bound-2)//q
            margin = exponent-2*length*(u+1)-3-(n+q-1).bit_length()
            assert margin > 0
            print("segment support", h, length, d, u, bound, exponent, margin)


def schedule_tests():
    maps = set()
    for q, p, sign in product(range(8), range(8), (-1, 1)):
        low, high, _ = transform(q, p, sign)
        maps.add(tuple(low[1 << i] for i in range(8))+tuple(high[1 << i] for i in range(7)))
    assert len(maps) == 128
    # Lower bounds on each branch's minimum derivative to the power 43/50.
    scale = 10**6
    mass = 0
    for denominator in range(5, 21):
        lo, hi = 0, scale
        while lo+1 < hi:
            middle = (lo+hi)//2
            if middle**50*denominator**86 <= scale**50*2**86:
                lo = middle
            else:
                hi = middle
        mass += lo
    assert mass > scale
    print("distinct maps", len(maps), "branch mass millionths", mass)
    for bits in (10, 12, 14, 16):
        width = 1 << bits
        words = set()
        for r in range(1, width//2, 2):
            n, a = width, r
            symbols = []
            while a:
                q, b = divmod(n, a)
                negative = 2*b > a
                if negative:
                    q, b = q+1, a-b
                symbols.append((q % 8, negative))
                n, a = a, b
            words.add(tuple(symbols))
        assert len(words)**50 >= 1 << (43*(bits-10))
        print("signed traces", bits, len(words), width//4)
    for bits in (55_365_499, 83_048_008):
        symbol_bits = 43*(bits-10)//50
        grammar_bits = symbol_bits-2*(bits+2).bit_length()
        print("schedule lower exponents", bits, symbol_bits, grammar_bits)



def affine_trace(n, a, b):
    """Composition on the dual, in parent-after-child order, reduced modulo eight."""
    f, g, h, k, x, y = 1, 0, 0, 1, 0, 0
    levels = 0
    while n:
        q, r = divmod(a, n)
        p, s = divmod(b, n)
        sign = 1
        if 2*r > n:
            q, r, s, sign = q+1, n-r, n-1-s, -1
        shift = p-int(sign < 0)
        x, y = (x+g*shift) % 8, (y+k*shift) % 8
        f, g, h, k = sign*g % 8, (f+q*g) % 8, sign*k % 8, (h+q*k) % 8
        levels += 1
        n, a, b = r, n, n-s+r-1
    return levels, f, g, h, k, x, y


@cache
def dual_values(x, y):
    return sum((choose(x, i) & choose(y, j-1)) << bit
               for bit, (i, j) in enumerate(INDICES))


def verify_witness(h, start, expected):
    """Check the two original prefixes without any Euclidean grouping or rotation."""
    step = 1 << (h//2)
    size = 1 << h
    values = [0]*6
    for r in (start, start ^ (step//2)):
        for t in range(r-size//2, size//2, step):
            for branch in (0, 1):
                v = inverse(t, prescribed(h), branch, 8*size)
                high, low = divmod(v+size//2, size)
                if branch == 0:
                    for j in range(2, 6):
                        values[j-2] ^= choose(high+1, j)
                if low % 2 == branch:
                    for j in (2, 3):
                        values[j+2] ^= choose(high+1, j)
    a2, a3, a4, a5, b2, b3 = values
    assert expected == "".join(map(str, (a2, a3, a4 ^ b2, a5 ^ b3)))
    print("direct pair", h, start, values)


def composition_tests():
    stats = Counter()
    for q, p, sign in product(range(8), range(8), (-1, 1)):
        low, high, _ = transform(q, p, sign)
        for x, y in product(range(8), repeat=2):
            point = dual_values(x, y)
            moved = (q*y+p+sign*x-int(sign < 0)) % 8
            assert low[point & 255] ^ high[point >> 8] == dual_values(y, moved)
            stats["dual checks"] += 1
    for h in range(5, 28, 2):
        step = 1 << (h//2)
        width = 2*step
        single, joint = {}, {}
        for rows in paired_lifts(h, prescribed(h), Counter()):
            clock = rows[0][0] % 2
            key = []
            for r, low, b, slope in rows:
                gate = 1+((2*step*width-1)//3-low)//step
                offsets = [b, b+width-gate] if clock else [b]
                states = moment_rows(width, slope, offsets, Counter())
                for index, (offset, state) in enumerate(zip(offsets, states)):
                    trace = affine_trace(width, slope, offset)
                    _, f, g, a, k, x, y = trace
                    det = (f*k-g*a) % 8
                    assert (g, k) == (width % 8, slope % 8)
                    assert det in (1, 7)
                    assert (slope*x-width*y+offset-width+int(det == 7)) % 8 == 0
                    entry = clock, index, slope % 8, offset % 8, trace
                    key.append(entry)
                    bits = weighted(state, clock)[:2 if index else 4]
                    if entry in single and single[entry][1] != bits:
                        if not stats["single collisions"]:
                            print("single witness", h, single[entry], (r, bits), entry)
                            assert index == 0
                            for prefix, reference in (single[entry], (r, bits)):
                                values = [inverse(t, prescribed(h), 0, 8 << h)
                                          for t in range(prefix-step**2, step**2, step)]
                                direct_bits = tuple(sum(choose((v+step**2)//(1 << h)+1, j)
                                                        for v in values) % 2 for j in range(2, 6))
                                assert direct_bits == reference
                        stats["single collisions"] += 1
                    else:
                        single[entry] = r, bits
            key = tuple(key)
            a2, a3, a4, a5, b2, b3 = shared_pair(rows, step, Counter())
            word = "".join(map(str, (a2, a3, a4 ^ b2, a5 ^ b3)))
            if key in joint and joint[key][1] != word:
                changed = joint[key][1][0] != word[0]
                if not stats["joint collisions"] or (changed and not stats["first bit"]):
                    print("pair witness", h, joint[key], (rows[0][0], word), key)
                    verify_witness(h, *joint[key])
                    verify_witness(h, rows[0][0], word)
                stats["first bit"] += int(changed)
                stats["joint collisions"] += 1
            else:
                joint[key] = rows[0][0], word
            stats["pair keys"] += 1
        if h >= 23 and stats["first bit"]:
            break
    print("composition", dict(stats))



if __name__ == "__main__":
    orbit_tests()
    moment_tests()
    panel_tests()
    work_tests()
    timing_test()
    segment_tests()
    schedule_tests()
    composition_tests()
