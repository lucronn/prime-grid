"""Order-three carries, displaced periods and inverse section ranks."""

from collections import Counter
from statistics import median
from time import process_time_ns

import numpy as np

from prime_norm_half_lottery_boundary import pack, selector
from prime_norm_half_lottery_corners import floor_parity
from prime_norm_half_lottery_lifts import rotation, simple
from prime_norm_half_lottery_pool import binary_rank
from prime_norm_half_lottery_orbits import first, second
from prime_norm_half_lottery_primitives import (
    MAIN, MASKS, pair_floors, prefix_bits, quotient_source, split_prefix,
)
from prime_norm_half_lottery_sines import prescribed
from prime_norm_half_lottery_toggles import direct


def polynomial_u(x):
    return x-4*x*x


def polynomial_v(y):
    return 48*y*y+57*y+17


def graph(size):
    """w(s) by inverse table of the second polynomial."""
    grid = np.arange(size, dtype=np.int64)
    lookup = np.empty_like(grid)
    lookup[polynomial_v(grid) % size] = grid
    return lookup[polynomial_u(grid) % size]


def high_bins(w, x, width):
    root = w[x % width] % width
    return (polynomial_u(x)//width-polynomial_v(root)//width) % 8


def parity(values):
    return int(np.bitwise_xor.reduce(values))


def original(h):
    bits = pack(direct(h, prescribed(h), Counter())[0]) >> 4
    return bits ^ (2*(bits & 1))


def mask(z, degrees):
    result = np.zeros_like(z)
    for d in degrees:
        result ^= (z & d) == d
    return result


def primitive(z, odd):
    low = mask(z, (5, 4, 2, 1))
    high = mask(z, (9, 8, 6, 5, 3, 1)) ^ (odd & mask(z, (1, 2)))
    return low | (2*high)


def unweighted(z, moved):
    # In moved the lifted height has been offset by -11 after shifting by U.
    return primitive(z, 0) ^ (2*(mask(z, (9, 10)) ^ mask(moved, (9, 10))))


def period_tests():
    stats = Counter()
    residues = np.arange(16)
    for odd in (0, 1):
        other = residues+11+8*odd
        assert np.array_equal(primitive(residues, odd) ^ primitive(other, odd), residues//4)
        assert np.array_equal(primitive(residues, odd), unweighted(residues, other-11))
    for h in range(5, 16, 2):
        q = 1 << h
        u = q//2
        k = (q+1)//3
        w = graph(8*q)
        v = w[(3*np.arange(8*q)) % (8*q)]
        old, whole, result = split_prefix(h, Counter())
        assert old == original(h)
        assert original(h+2) == whole ^ result ^ 2
        assert result == parity(v[:k]//(4*u)) == parity(w[:q:3]//(4*u))

        s = np.arange(q)
        root = w[:q] % q
        left = polynomial_u(s)
        right = polynomial_v(root)
        assert np.all((left-right) % q == 0)
        carry = (left//q-right//q) % 8
        assert np.array_equal(carry, w[:q]//q)
        stats["low-root lifts"] += q
        stats["one marginal wrong"] += int(np.count_nonzero((left//q % 8)//2 != carry//2))
        stats["dropped weight"] += parity(carry//2) != result
        stats["last point"] += int(carry[q-2]//2 != 0)

        # Align s+1/3 with t=(s+K) modulo U, including the wrap.
        s = s[:u]
        t = (s+k) % u
        z = v[t]//u
        shifted = (w[3*s+1]//u+2) % 16
        assert np.array_equal(shifted, (z+(t < k)*(11+8*t)) % 16)
        raw = primitive(z, t % 2) ^ primitive(shifted, t % 2)
        assert np.array_equal(raw, (t < k)*(z//4))
        assert parity(raw) == result
        main = unweighted(z, v[t+u]//u-11)
        alt = unweighted(shifted, w[3*(s+u)+1]//u-9)
        assert np.array_equal(raw, main ^ alt)
        stats["primitive points"] += u
        stats["ignored parity"] += int(np.count_nonzero(raw != primitive(z, 0) ^ primitive(shifted, 0)))
        bad_offset = primitive(z, t % 2) ^ primitive(shifted-2, t % 2)
        stats["omitted offset"] += int(np.count_nonzero(raw != bad_offset))

        for index, width in enumerate((4*u, 8*u)):
            target = (result >> index) & 1
            # v' = -1 mod 4, so the ordinary second-moment change costs K mod 2.
            ticks = np.arange(width)
            first = high_bins(w, 3*ticks, width)
            second = high_bins(w, 3*(ticks+k), width)
            assert 1 ^ parity(((first ^ second) >> 1) & 1) == target

            # On the tripled input w' = 1 mod 8. Include the two order-three masks.
            answer = parity(((ticks[:q]+2*width) % 3 != 0).astype(np.int64))
            for start in (0, q):
                x = ticks+start
                bins = high_bins(w, x, width)
                weight = (x+width) % 3 != 0
                answer ^= parity((bins >> 1) & 1) ^ parity(weight & bins)
            assert answer == target
            stats["larger period bits"] += 1
        print("third", h, "old/full/residual", old, whole, result,
              "occupied joint cells", len(set(zip((t < k).tolist(), (t % 2).tolist(), z.tolist()))))
    print("whole periods", dict(stats))


# The two bits of a field element are the coefficients of 1 and omega.
POWERS = np.array((1, 2, 3), dtype=np.uint8)
MUL = np.array(((0, 0, 0, 0), (0, 1, 2, 3), (0, 2, 3, 1), (0, 3, 1, 2)), dtype=np.uint8)


def colors(inputs):
    return POWERS[inputs % 3]


def bit_rows(bits):
    return [int.from_bytes(row, "little") for row in np.packbits(bits, axis=1, bitorder="little")]


def field_rank(rows):
    """Expand each row and its omega multiple in the binary basis."""
    both = np.vstack((rows, MUL[2, rows]))
    rank = binary_rank(bit_rows(np.hstack((both & 1, both >> 1))))
    assert rank % 2 == 0
    return rank//2


def hasse(values):
    out = values.copy()
    step = 1
    while step < values.size:
        block = out.reshape(-1, 2*step)
        block[:, :step] ^= block[:, step:]
        step *= 2
    return out


def measure(width):
    output = graph(width)
    weights = np.empty(width, dtype=np.uint8)
    mass = MUL[3, MUL[1 ^ POWERS[width % 3], 1 ^ POWERS[width % 3]]]
    weights[output] = MUL[mass, colors(np.arange(width))]
    assert parity(weights) == 1
    return weights


def carry_coefficients():
    for n in range(3, 17):
        p = 1 << n
        w = graph(2*p)
        curve = measure(2*p)
        assert np.array_equal(curve[:p] ^ curve[p:], measure(p))
        first = parity(colors(np.arange(p))[w[:p] >= p])
        numerator = MUL[3, first] ^ POWERS[p % 3]
        denominator = 1 ^ POWERS[p % 3]
        result = hasse(curve)
        assert MUL[result[p], denominator] == numerator
        assert np.array_equal(result[:p], hasse(measure(p)))
    print("twisted coefficients", n-2)


def sections():
    stats = Counter()
    for n in range(4, 10):
        size = 1 << n
        total = size*size
        axis = np.arange(size)
        inverse = np.empty(total, dtype=np.int64)
        inverse[graph(total)] = np.arange(total)
        full = inverse.reshape(size, size).T
        low, high = full % size, full//size
        assert np.all(low == low[:, :1])
        intercept = high[:, 0]
        slope = (high[:, 1]-intercept) % size
        assert np.array_equal(high, (intercept[:, None]+slope[:, None]*axis) % size)
        assert set(slope) == set(range(1, size, 8))
        assert np.all(np.bincount(slope)[1::8] == 8)
        weights = measure(total)
        moments = hasse(weights)
        raw_rank = field_rank(weights.reshape(size, size))
        assert raw_rank == field_rank(moments.reshape(size, size))
        positions = np.unique(slope, return_index=True)[1]
        units = slope[positions]
        ranks = []
        for base in (intercept[positions], np.zeros_like(units), (7*units**2+5*units+9) % size):
            affine = (base[:, None]+units[:, None]*axis) % size
            samples = colors(affine)
            rank = field_rank(samples)
            ranks.append(rank)
            expected = (units[:, None]*axis % size) % 3 != -size % 3
            zero = np.bitwise_xor.reduce(MUL[samples, samples], axis=1)
            assert np.all(zero)
            for lag in range(size) if n <= 6 else (0, 1, 3, 7, size//2, size-1):
                actual = np.bitwise_xor.reduce(MUL[samples, np.roll(samples, lag, axis=1)], axis=1)
                assert np.array_equal(actual, zero*expected[:, lag])
                stats["correlations"] += len(units)
            assert np.all(expected[:, 3::8].sum(axis=1) % 2)
            assert binary_rank(bit_rows(expected[:, 3::8])) == size//8
            assert rank*(rank+1)//2 >= size//8
            stats["summaries"] += 1
        assert raw_rank >= ranks[0]
        print("sections", size, "actual rank", raw_rank, "representatives", ranks, "squared", size//8)
    print("section controls", dict(stats))


def unequal_sections():
    checks = Counter()
    for n in range(4, 7):
        size = 1 << n
        for ratio in (8, 4, 2, 1):
            height = size*size//ratio
            total = size*height
            inverse = np.empty(total, dtype=np.int64)
            inverse[graph(total)] = np.arange(total)
            raw = inverse[:height]
            y = np.arange(height)
            inv = np.empty(size, dtype=np.int64)
            inv[1::2] = [pow(i, -1, size) for i in range(1, size, 2)]
            slopes = (96*y+57)*inv[(1-8*raw) % size] % size
            bins = raw//height
            expected = (slopes[:, None]*np.arange(size)+bins[:, None]) % size
            assert np.array_equal(inverse.reshape(size, height).T//height, expected)
            keys = slopes*size+bins
            counts = np.bincount(keys, minlength=size*size).reshape(size, size)
            collisions = int((counts**2).sum())
            assert collisions < height+32*height*height//(size*size)
            best = max(np.count_nonzero(counts, axis=1))
            assert 5*best >= size
            observed = height
            for gap in range(size//8, height, size//8):
                step = 8*(gap & -gap)
                deltas = (inverse[gap:gap+height]-raw) % total
                assert np.all(deltas % step == deltas[0] % step)
                assert np.all(np.bincount(deltas//step) == step//size)
                assert np.count_nonzero(np.minimum(deltas, total-deltas) < height) <= 4*height//size
                valid = deltas[:height-gap]
                assert np.count_nonzero(np.minimum(valid, total-valid) < height) <= 2*height//size
                observed += 2*int(np.count_nonzero(keys[gap:] == keys[:-gap]))
                checks["gaps"] += 1
                checks["starts"] += height
            assert observed == collisions
            bound = selected_intercepts(inverse, height, size)
            assert best >= bound
            checks["constructed"] += bound
            samples = colors(expected)
            for slope in range(1, size, 8):
                assert field_rank(samples[slopes == slope]) == np.count_nonzero(counts[slope])
                checks["slope ranks"] += 1
            rank = field_rank(samples)
            assert rank >= best
            print("unequal", size, height, "collisions", collisions, "best", best, "rank", rank)
    print("unequal controls", dict(checks))


def selected_intercepts(inverse, height, size):
    """Select a collision-free progression at the single slope one."""
    step = height//size
    for r in range(step):
        value = int(inverse[r])
        derivative = (96*r+57)*pow(1-8*value, -1, 2*size) % (2*size)
        if derivative % size == 1 and (derivative > 1 or step == size//8):
            break
    else:
        raise AssertionError("missing slope")
    indices = np.arange(size)
    a = (96*r+57)*pow(1-8*value, -1, size**2) % (size**2)
    quadratic = (48+4*a*a)*pow(1-8*value, -1, size**2) % (size**2)
    assert quadratic % 8 == 4
    cubic = height*(size//2) if step == size//8 else 0
    predicted = (value+a*step*indices+quadratic*step**2*indices**2+cubic*indices) % (height*size)
    assert np.array_equal(predicted, inverse[r+step*indices])
    if step == size//8:
        chosen = indices[int(derivative == 1)::4]
    else:
        chosen = indices[::2]
    assert len(np.unique(predicted[chosen]//height)) == len(chosen)
    return len(chosen)


def physical_sizes():
    for h in (110_730_997, 166_096_015):
        for length in (h+2, h+3):
            suffix = (length+3)//3
            ratio_bits = 3*suffix-length
            assert 1 <= ratio_bits <= 3
            rank_bits = suffix-(2 if ratio_bits == 3 else 1)
            assert rank_bits >= 36_910_331
            print("physical", h, "coefficient list log2", length, "rank log2 at least", rank_bits)


def newton_degree(bits):
    packed = int.from_bytes(np.packbits(bits, bitorder="little"), "little")
    step = 1
    degree = 0
    while step < len(bits):
        step *= 2
    while step > 1:
        step //= 2
        shifted = packed >> step
        difference = shifted ^ (packed & ((1 << step)-1))
        if difference:
            degree += step
            packed = difference
        else:
            packed &= (1 << step)-1
    return degree if packed else -1


def degree_tests():
    checks = Counter()
    for h in range(5, 14, 2):
        u = 1 << (h-1)
        k = (2*u+1)//3
        for order in (4, 8):
            p = order*u
            w = graph(2*p)
            bits = w//p
            assert newton_degree(bits) == p
            # Follow the stride-three orbit to sum each cyclic window in linear work.
            indices = 3*np.arange(2*p+k-1) % (2*p)
            running = np.concatenate(([0], np.bitwise_xor.accumulate(bits[indices])))
            windows = running[k:] ^ running[:-k]
            assert newton_degree(windows) == p
            v = w[indices[:2*p]]
            z = v//u
            extra_bit = graph(4*p)[3*np.arange(2*p) % (4*p)]//p
            lifted = (extra_bit >> 1) & 1
            for degree in range(1, order+2):
                values = (z & degree) == degree
                assert newton_degree(values) == degree*u
                summed = np.bitwise_xor.accumulate(np.tile(values.astype(np.int64), 2))
                summed = summed[u:] ^ summed[:-u]
                assert newton_degree(summed[:2*p]) == (degree-1)*u+1
                checks["degrees"] += 1
            assert np.array_equal(lifted[:-p] ^ lifted[p:], 1 ^ bits[indices[:p]])
            checks["translated windows"] += 2*p
    print("Newton controls", dict(checks))


def pairs(h, residual, checks=None):
    """Both low classes of a shared slope from one even horizontal point."""
    m = 1 << (h//2)
    b = m if residual else m//2
    n = 4*b
    width = n*b
    center = 0 if residual else width//2
    k = (2*m*m+1)//3
    walk = rotation(-pow(3, -1, 64*b*b), 4*b)
    for i in range(b//2):
        if i:
            next(walk)
        horizontal, y = next(walk)
        t = horizontal//2
        v = (y-1)//2
        d = (1-24*t)*pow(16*y+3, -1, 8*n) % (8*n)
        other = v+d*(b//2)+3*b*b
        rows = []
        for x, value, derivative in ((t, v, d), (t+b//2, other, d+3*n)):
            origin, r = divmod(x, b)
            count = (k+b-1-r)//b
            a = (derivative+3*n-6*n*(origin % 2)) % (4*n)
            base = ((value+center)//b-derivative*origin+3*n*(origin % 2)) % (4*n)
            rows.append((count, a, base))
            if checks is not None:
                assert horizontal % 2 == 0 and y % 2 == 1
                assert r+b*(count-1) < k <= r+b*count
                checks["rows"] += 1
                for j in range(count):
                    source = quotient_source(r+b*j, m*m)[0]
                    expected = (source+center)//width % 4
                    plain = (a*j+base)//n % 4
                    assert expected == plain ^ (j & 2)
                    checks["terms"] += 1
                    checks["ignored bend"] += plain != expected
        assert rows[0][1] % n == rows[1][1] % n
        yield n, rows


def clipped(n, rows, stats=None):
    """Accumulate sum y, sum binom(y,2), sum i*y modulo two for two intervals."""
    common = rows[0][1] % n
    active = [(count, base, a//n) for count, a, base in rows]
    stack = []
    while active:
        q, remainder = divmod(common, n)
        children = []
        step = []
        for count, base, extra in active:
            p, low = divmod(base, n)
            length, child = divmod(remainder*count+low, n)
            step.append((count, q+extra, p, length))
            if length:
                children.append((length, child, 0))
        if stats is not None:
            stats["levels"] += 1
            stats["divisions"] += 1+2*len(active)
        stack.append(step)
        active = children
        common, n = n, remainder
    states = []
    for step in reversed(stack):
        results = []
        child = iter(states)
        for count, q, p, length in step:
            first = second = mixed = 0
            if length:
                first, above, product = next(child)
                second = product ^ ((length-1) & first)
                mixed = above ^ ((count-1) & first)
            tri = (count >> 1) & 1
            second ^= (q & mixed) ^ (p & first) ^ (q & (count & 3 == 3))
            second ^= (((q >> 1) ^ (p & q)) & tri) ^ ((p >> 1) & count & 1)
            mixed ^= (q ^ p) & tri
            first ^= (q & tri) ^ (p & count & 1)
            results.append((first, second, mixed))
        states = results
    return (states[0][0] ^ states[1][0]) | ((states[0][1] ^ states[1][1]) << 1)


def fast(h, residual, shared, stats=None, checks=None):
    answer = 0
    for n, rows in pairs(h, residual, checks):
        if stats is not None:
            stats["pairs"] += 1
        if shared:
            answer ^= clipped(n, rows, stats)
        for count, a, base in rows:
            answer ^= 2*int(count % 4 == 3)
            if not shared:
                answer ^= floor_parity(count, n, a, base, stats)
                answer ^= 2*floor_parity(count, 2*n, a, base, stats)
    return answer


def direct_prefix(h):
    """Independent two-floor control on each of the m original classes."""
    m = 1 << (h//2)
    k = (2*m*m+1)//3
    result = 0
    for r in range(m):
        v, derivative = quotient_source(r, m*m)
        count = (k+m-1-r)//m
        result ^= pair_floors(count, m, derivative % (4*m), v//m+m//2)
    return result


def joint(h, stats=None):
    m = 1 << (h//2)
    old = complete = residual = 0
    for n, rows in pairs(h, True):
        for count, slope, base in rows:
            old ^= pair_floors(count, m, slope, base+m//2)
            complete ^= pair_floors(m, n, slope, base+2*m)
            complete ^= pair_floors(m, n, slope, base+5*m)
            residual ^= pair_floors(count, n, slope, base) ^ (2*int(count % 4 == 3))
            if stats is not None:
                stats["calls"] += 8
    return old, complete, residual


def clipped_tests():
    count = 0
    for n in range(1, 33):
        for a in range(-n, n+1):
            for b in range(-3, n+1):
                rows = [(b % (n+1), a, b), (n-b % (n+1), a+3*n, n-2*b)]
                answer = 0
                for length, slope, base in rows:
                    answer ^= pair_floors(length, n, slope, base)
                assert clipped(n, rows) == answer
                count += 1
    print("partial moments", count)


def short_tests():
    checks = Counter()
    for h in range(5, 24, 2):
        p, c, r = split_prefix(h, Counter())
        joint_cost = Counter()
        assert joint(h, joint_cost) == (p, c, r)
        assert joint_cost["calls"] == 8*(1 << (h//2))
        assert p == prefix_bits(h) == direct_prefix(h)
        assert r == c ^ 2 ^ prefix_bits(h+2)
        for residual, expected in enumerate((p, r)):
            ordinary, shared = Counter(), Counter()
            assert expected == fast(h, residual, False, ordinary, checks if h <= 15 else None)
            assert expected == fast(h, residual, True, shared)
            assert ordinary["pairs"] == shared["pairs"] == (1 << (h//2+residual-2))
            if h >= 17:
                print("short", h, "PR"[residual], "pairs", shared["pairs"],
                      "divisions", ordinary["divisions"], shared["divisions"])
    print("short controls", dict(checks))


def timings():
    h = 23
    expected = split_prefix(h, Counter())
    cases = [(split_prefix, (h, Counter()), expected), (joint, (h,), expected),
             (direct_prefix, (h,), expected[0])]
    for residual in (False, True):
        for shared in (False, True):
            cases.append((fast, (h, residual, shared), expected[2*residual]))
    for method, args, target in cases:
        times = []
        for _ in range(3):
            start = process_time_ns()
            result = method(*args)
            times.append(round((process_time_ns()-start)/1e6, 3))
            assert result == target
        print("CPU ms", method.__name__, args[1:] if method is fast else (), median(times), times)


def branch_windows(h):
    """Sum both original branch weights on every translated vertical interval."""
    size = 1 << h
    q = 8*size
    y = np.arange(q, dtype=np.int64)
    table = np.empty_like(y)
    value = np.zeros(q, dtype=np.uint8)
    for e in (0, 1):
        table[first(y, e) % q] = y
        roots = table[(prescribed(h)-second(y)) % q]
        codes = np.asarray(MAIN, dtype=np.uint8)[(roots+size//2)//size % 8]
        if e == 0:
            value ^= codes
        value ^= ((codes & 3) << 2)*((roots % 2 == e).astype(np.uint8))
    prefix = np.empty(q+size+1, dtype=np.uint8)
    prefix[0] = 0
    prefix[1:] = np.bitwise_xor.accumulate(np.concatenate((value, value[:size])))
    lower = (-size//2-y) % q
    windows = prefix[lower] ^ prefix[lower+size]
    assert windows[0] == selector(pack(direct(h, prescribed(h), Counter())[0]))
    return windows


def inverse_jumps(h):
    """Pointwise inverse formula, retaining all r-dependent terms at new origins."""
    size = 1 << h
    q = 8*size
    x = np.arange(q, dtype=np.int64)
    inverse = np.empty_like(x)
    inverse[(18*x*x+3*x) % q] = x
    f = inverse[(-24*x*x-9*x-1) % q]
    y = (-size//2-1-x) % q
    bins, r = np.divmod(f[y]-1, size)
    masks = np.asarray(MASKS, dtype=np.uint8)
    row = 2*(r % 2)+(r < (size-2)//3)
    d = -(1+4*r)*bins
    start = (1+4*r)*d+2*r+4
    delta = masks[row, start % 8] ^ masks[row, (start-1-4*r) % 8]
    return f, (delta & 15) ^ ((delta >> 4) << 2)


def selected_rows(f, size, n):
    total = 8*size
    height = total//n
    step = height//n
    for r in range(0, n//2, 2):
        a = -(16*r+3)*pow(12*int(f[r])+1, -1, 2*n) % (2*n)
        if a == n+1:
            break
    else:
        raise AssertionError("slope one unavailable")
    assert 0 < r < n//2
    if step == n//2:
        offsets = np.arange(0, n//8, 2)
    else:
        start = 0 if f[r] % height < height//2 else n//2
        offsets = np.arange(start, start+n//8)
    rows = r+step*offsets
    assert len(np.unique(f[rows]//height % (n//8))) == len(rows)
    assert np.all(f[rows] % 4 == f[r] % 4)
    columns = np.arange(n)
    assert np.array_equal(f[rows[:, None]+height*columns]//height,
                          (f[rows, None]//height+columns) % n)
    return height-1-rows


def sharp_rows(n):
    """At H=2N² one of two offsets yields N/2+1 constant-floor samples."""
    height = 2*n*n
    total = n*height

    def root(y):
        return simple(18, 3, 24*y*y+9*y+1, (y+1) % 2, total)

    for r in range(0, n//2, 2):
        if -(16*r+3)*pow(12*root(r)+1, -1, 2*n) % (2*n) == n+1:
            break
    else:
        raise AssertionError("missing prescribed slope")
    assert 0 < r < n//2
    assert (root(r+n)-root(r)) % height == n+n*n
    for start in (r, r+n):
        a = root(start) % height
        cut = (height-a+2*n-1)//(2*n)
        if cut != n//2:
            break
    assert cut != n//2
    first_t = 0 if cut > n//2 else cut
    rows = [start+2*n*t for t in range(first_t, first_t+n//2+1)]
    assert rows[-1] < height
    assert len({(a+2*n*t)//height for t in range(first_t, first_t+n//2+1)}) == 1
    bins = np.array([root(y)//height for y in rows])
    assert len(set(bins[:-1] % (n//2))) == n//2
    assert (bins[-1]-bins[0]) % n == n//2
    columns = np.arange(n)
    for y, b in zip(rows, bins):
        for j in (0, 1, n//2, n-1):
            assert root(y+j*height)//height == (b+j) % n
    gamma = (2*root(rows[0])+2) % 8
    word = (gamma-((bins[:, None]+columns) % n)//(n//8)) % 8
    values = np.array([pack((d & i) == i for i in range(1, 5)) for d in range(8)])[word]
    for test in range(1, 16):
        project = np.array([(test & j).bit_count() % 2 for j in range(16)], dtype=np.uint8)
        assert binary_rank(bit_rows(project[values])) == test.bit_length()*(n//8)+1
    print("sharp", n, "height", height, "offset", start, "cut", cut, "samples", len(rows))
    return height-1-np.array(rows)


def final_windows():
    stats = Counter()
    differences = np.array([pack((d & i) == i for i in range(1, 5)) for d in range(8)])
    for h in (7, 9, 11, 13, 15):
        size = 1 << h
        q = 8*size
        n = 1 << ((h+4)//3)
        height = q//n
        windows = branch_windows(h)
        changes = windows ^ np.roll(windows, -1)
        f, expected = inverse_jumps(h)
        assert np.array_equal(expected, changes)
        c = np.arange(1, q, 2)
        x = f[(-size//2-1-c) % q]
        d = -((x-1)//size)
        gamma = 2*(x-1)+4
        assert np.array_equal(changes[c], differences[(d+gamma) % 8])
        stats["origins"] += q
        stats["missing phase"] += int(np.count_nonzero(changes[c] != differences[d % 8]))
        rows = selected_rows(f, size, n) if n >= 32 else np.array([], dtype=int)
        sharp = sharp_rows(n) if h == 13 else None
        assert np.all(rows < height-1)
        ranks = []
        for test in range(1, 16):
            project = np.array([(test & j).bit_count() % 2 for j in range(16)], dtype=np.uint8)
            jumps = project[changes].reshape(n, height).T
            values = project[windows].reshape(n, height).T
            if len(rows):
                assert binary_rank(bit_rows(jumps[rows])) == len(rows)
                assert binary_rank(bit_rows(values[rows] ^ values[rows+1])) == len(rows)
            rank = binary_rank(bit_rows(values))
            limit = test.bit_length()*(n//8)+1
            assert len(rows) <= rank <= limit
            if sharp is not None:
                assert binary_rank(bit_rows(values[sharp] ^ values[sharp+1])) == rank == limit
            ranks.append(rank)
            stats["projections"] += 1
        print("final", h, "shape", height, n, "certificate", len(rows), "ranks", ranks)
    print("vertical controls", dict(stats))
    for n in (128, 512):
        sharp_rows(n)
    for h in (110_730_997, 166_096_015):
        suffix = (h+4)//3
        slack = h+3-3*suffix
        assert slack == 1
        print("joint", h, "rank = d times 2^e + 1, e =", suffix-3)


if __name__ == "__main__":
    period_tests()
    final_windows()
    clipped_tests()
    short_tests()
    timings()
    degree_tests()
    unequal_sections()
    physical_sizes()
    carry_coefficients()
    sections()
