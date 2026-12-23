"""Finite boundary corrections for the full-period conic calibration."""

from collections import Counter
from functools import cache
from itertools import product
from math import gcd
from statistics import median
from time import process_time_ns

from pell import floor_sum
from prime_norm_half_lottery_corners import (
    affine_trace, choose, dual_values, moment_rows, paired_lifts, prescribed,
    shared_pair, subscripts, transform, weighted,
)
from prime_norm_half_lottery_orbits import inverse, second
from prime_norm_half_lottery_pool import binary_rank
from prime_norm_half_lottery_toggles import direct


# Newton coordinates in L=aX-nY and K=uX+vY. The two final tests are sums.
MIXED = ((0, 1), (1, 1), (2, 1), (0, 2), (1, 2), (0, 3), (1, 3), (2, 2))
AXIAL = tuple((i, 0) for i in range(5))
READOUTS = (3, 7)


def chart(n, a):
    """Coefficients of K. The chosen determinant is one modulo eight."""
    return (n % 8, 0) if n % 2 else (0, a % 8)


@cache
def point(x, y):
    mixed = sum((choose(x, i) & choose(y, j)) << pos for pos, (i, j) in enumerate(MIXED))
    mixed ^= choose(y, 4)*192
    pure = sum(choose(x, i) << i for i in range(5))
    return mixed, pure


@cache
def column(n, a, k, height):
    u, v = chart(n, a)
    mixed = pure = 0
    for j in range(height):
        part, axis = point((a*k-n*j) % 8, (u*k+v*j) % 8)
        mixed ^= part
        pure ^= axis
    return mixed, pure


def board(n, a, b):
    """Direct control at a primitive integer lift of the residue data."""
    mixed = pure = 0
    for x in range(n):
        part, axis = column(n % 8, a % 8, x % 8, ((a*x+b)//n) % 8)
        mixed ^= part
        pure ^= axis
    return mixed, pure


def axis_table():
    data = bytearray(512)
    for n, a in product(range(8), repeat=2):
        if not (n | a) & 1:
            continue
        length = n or 8
        lift = a
        while gcd(length, lift) != 1:
            lift += 8
        for b in range(8):
            data[(n*8+a)*8+b] = board(length, lift, b)[1]
    return data


def linear_table(columns):
    data = bytearray([0])
    for item in columns:
        data.extend(bytes(x ^ item for x in data))
    return data


def pullback(test):
    """Encode the 13 observed Newton coefficients of an output at a time."""
    def coefficient(i, j):
        result = 0
        for x in subscripts(i):
            for y in subscripts(j):
                result ^= test(x, y)
        return result

    mixed = [coefficient(i, j) for i, j in MIXED]
    assert coefficient(3, 1) == 0
    assert coefficient(0, 4) == mixed[6] ^ mixed[7]
    return linear_table(mixed), linear_table(coefficient(i, 0) for i, _ in AXIAL)


def readout(a, x, y):
    bend = 7 if a == 3 else 3
    value = a*y+1+bend*x*x
    return sum(choose(value, j) << (j-1) for j in range(1, 5))


def boundary_table():
    data = bytearray(8192)
    for n, r, q, p, negative in product(range(8), range(8), range(8), range(8), range(2)):
        if not (n | r) & 1:
            continue
        sign = 1-2*negative
        a = (q*n+sign*r) % 8
        value = 0
        for x in range(n):
            height = (q*x+p+sign*r) % 8
            value ^= column(n, a, x, height)[0]
        data[(((n*8+r)*8+q)*8+p)*2+negative] = value
    return data


def make_tables():
    shear = []
    for negative, c, e in product(range(2), range(8), range(8)):
        sign = 1-2*negative
        shear.append(pullback(lambda x, y: point((-sign*x) % 8, (y+c*x+e) % 8)[0]))
    translate = []
    for d in range(8):
        linear, pure = pullback(lambda x, y: point((x+d) % 8, y)[0])
        assert not any(pure)
        translate.append(linear)
    outputs = {a: pullback(lambda x, y: readout(a, x, y)) for a in READOUTS}
    return axis_table(), boundary_table(), shear, translate, outputs


def reduced_rows(n, a, offsets, shifts, tables, stats):
    """Return only the mixed bytes, using one common centered slope descent."""
    axis, boundary, shear, translate, _ = tables
    steps = []
    while n:
        q, r = divmod(a, n)
        negative = int(2*r > n)
        if negative:
            q, r = q+1, n-r
        codes = []
        children = []
        for b in offsets:
            p, s = divmod(b, n)
            if negative:
                s = n-1-s
            child = n-s+r-1
            codes.append((p % 8, child % 8))
            children.append(child)
        steps.append((n % 8, r % 8, q % 8, negative, codes))
        n, a, offsets = r, n, children
    stats["pairs"] += 1
    stats["levels"] += len(steps)
    stats["updates"] += len(steps)*len(offsets)
    states = [0]*len(offsets)
    for level in reversed(range(len(steps))):
        n, r, q, negative, codes = steps[level]
        sign = 1-2*negative
        child_u, child_v = chart(r, n)
        for i, (p, child_b) in enumerate(codes):
            quotient = (q+shifts[i]) % 8 if level == 0 else q
            u, v = chart(n, quotient*n+sign*r)
            c = (sign*v*child_v-(u+quotient*v)*child_u) % 8
            d = -n*(p-negative) % 8
            e = v*(p-negative) % 8
            linear, correction = shear[(negative*8+c)*8+e]
            pure = axis[(r*8+n)*8+child_b] if level+1 < len(steps) else 0
            moved = linear[states[i]] ^ correction[pure]
            index = (((n*8+r)*8+quotient)*8+p)*2+negative
            states[i] = translate[d][moved] ^ boundary[index]
    return states


def read_bits(slope, offset, state, tables):
    axis, _, _, _, outputs = tables
    linear, correction = outputs[slope % 8]
    return linear[state] ^ correction[axis[(slope % 8)*8+offset % 8]]


def pack(bits):
    return sum(int(v) << i for i, v in enumerate(bits))


def unpack(value, width):
    return tuple(value >> i & 1 for i in range(width))


def table_tests(tables):
    axis, boundary, shear, translate, outputs = tables
    payload = len(axis)+len(boundary)+sum(map(len, translate))
    payload += sum(len(a)+len(b) for a, b in shear+list(outputs.values()))
    assert payload == 48192
    for x, y in product(range(8), repeat=2):
        state, pure = point(x, y)
        for neg, c, e in product(range(2), range(8), range(8)):
            linear, correction = shear[(neg*8+c)*8+e]
            result = point(((2*neg-1)*x) % 8, (y+c*x+e) % 8)[0]
            assert linear[state] ^ correction[pure] == result
        for d in range(8):
            assert translate[d][state] == point((x+d) % 8, y)[0]
        for a in READOUTS:
            linear, correction = outputs[a]
            assert linear[state] ^ correction[pure] == readout(a, x, y)
    print("point identities", 64*138, "payload", payload)

    # Moving only K by cL+e already realizes the full observed mixed span.
    for a, (read, _) in outputs.items():
        tests = []
        ranks = []
        for bit in range(4):
            for linear, _ in shear[64:]:
                tests.append(pack(read[linear[1 << j]] >> bit & 1 for j in range(8)))
            ranks.append(binary_rank(tests))
        assert ranks == [1, 3, 5, 8]
        print("mixed readout ranks", a, ranks)


def board_tests(tables):
    stats = Counter()
    for n in range(1, 65):
        for a in range(n):
            if gcd(n, a) != 1:
                continue
            offsets = list(range(n))+[-n-3, 2*n+1]
            for slope in (a, a-n):
                states = reduced_rows(n, slope, offsets, [0]*len(offsets), tables, stats)
                for b, state in zip(offsets, states):
                    axis = tables[0][((n % 8)*8+slope % 8)*8+b % 8]
                    assert (state, axis) == board(n, slope, b), (n, slope, b)
                    stats["boards"] += 1
                    if n % 8 == 0 and slope % 4 == 3:
                        full, = moment_rows(n, slope, [b], Counter())
                        assert read_bits(slope, b, state, tables) == pack(weighted(full, int(slope % 8 == 3)))
                        stats["readouts"] += 1
    print("boards", dict(stats))


def six(main, shifted):
    result = main
    if shifted is not None:
        result |= ((main ^ shifted) & 1) << 4
        result |= (((main ^ shifted) >> 1 ^ shifted) & 1) << 5
    return result


def selector(value):
    return (value & 15) ^ ((value >> 4) << 2)


def endpoints(rows, m):
    n = 2*m
    slopes, offsets = [], []
    for r, u, b, slope in rows:
        offsets.append(b)
        slopes.append(slope)
        if r % 2:
            gate = (m*n+3*u)//(3*m)
            offsets.append(b+gate)
            slopes.append(slope)
    return slopes, offsets


def pair_bytes(slopes, offsets, n, tables, stats):
    states = reduced_rows(n, slopes[0] % n, offsets, [a//n for a in slopes], tables, stats)
    result = linear = 0
    clock = int(len(states) == 4)
    for i in range(0, len(states), 1+clock):
        main, cut = read_bits(slopes[i], offsets[i], states[i], tables), None
        pure, other = read_bits(slopes[i], offsets[i], 0, tables), None
        if clock:
            cut = read_bits(slopes[i+1], offsets[i+1], states[i+1], tables)
            other = read_bits(slopes[i+1], offsets[i+1], 0, tables)
        result ^= six(main, cut)
        linear ^= six(pure, other)
    return result, linear


def lower_sums(d, stats):
    """Four short sums of the limiting root bits, including the second cut."""
    m = 1 << d
    step = 1 << ((d+1)//2)
    n = m//step
    c = 4 if d % 2 else 6
    target = -pow(3, -1, 8*m)
    p = q = odd = shifted = 0
    for x in range(step):
        v = inverse(x, target, 0, 8*m)
        a = -(16*x+3)*pow(12*v-1, -1, 8*n) % (8*n)
        b = v//step
        first = (floor_sum(n, 2*n, a, b)+c*n//4) % 2
        p ^= first
        stats["lower floors"] += 1
        if x % 2:
            odd ^= first
            offset = ((v+2*target) % (8*m))//step
            shifted ^= (floor_sum(n, 2*n, a, offset)+c*n//4) % 2
            stats["lower floors"] += 1
        if d % 2:
            q ^= (floor_sum(n, 4*n, a, b)+n//2) % 2
            stats["lower floors"] += 1
        else:
            q ^= (floor_sum(n//2, 4*n, 2*a, b)+floor_sum(n//2, 4*n, 2*a, b+a+6*n)) % 2
            stats["lower floors"] += 2
    return p, q, odd, shifted


def main_zero(n, a):
    c = 7 if a % 8 == 3 else 3
    result = 0
    for k in range(n):
        y = a*k//n+1+c*k*k
        result ^= sum(choose(y, j) << (j-2) for j in range(2, 6))
    return result


def crossings(n, a, b):
    c = 7 if a % 8 == 3 else 3
    s = -pow(a, -1, 8*n) % (8*n)
    result = 0
    for t in range(1, b+1):
        x = c*t*t-a*(s*t//n)
        result ^= sum(choose(x, j) << (j-1) for j in range(1, 5))
    return result


def aggregate_tests(tables):
    stats = Counter()
    for h in range(5, 24, 2):
        d = h//2
        m = 1 << d
        n = 2*m
        physical = prescribed(h)
        if h <= 9:
            targets = range(1, 1 << h, 4)
        elif h <= 15:
            targets = (physical, 1, 5, 13, -7, physical+4)
        else:
            targets = (physical,)
        if 16 <= n <= 512:
            base = 0
            for a in range(3, 2*n, 4):
                zero = main_zero(n, a)
                base ^= zero
                assert zero ^ main_zero(n, a+2*n) == (12 if a % 8 == 3 else 0)
                stats["zero shift checks"] += 1
            assert base == 12
        for target in targets:
            total = linear = base = change = lift = 0
            for rows in paired_lifts(h, target, Counter()):
                slopes, offsets = endpoints(rows, m)
                result, pure = pair_bytes(slopes, offsets, n, tables, stats)
                assert result == pack(shared_pair(rows, m, Counter()))
                total ^= result
                linear ^= pure
                zeros = [0]*len(slopes)
                dry, _ = pair_bytes(slopes, zeros, n, tables, Counter())
                base ^= dry
                if rows[0][0] % 2:
                    lift ^= sum(a//(2*n) for a in slopes[::2]) % 2
                if h <= 9 or target == physical and h <= 13:
                    crossed = 0
                    for i in range(0, len(slopes), len(slopes)//2):
                        val = crossings(n, slopes[i], offsets[i])
                        other = crossings(n, slopes[i+1], offsets[i+1]) if len(slopes) == 4 else None
                        crossed ^= six(val, other)
                    assert crossed ^ dry == result
                    change ^= crossed
                    stats["crossed pairs"] += 1
            if h >= 7:
                assert lift == 0 and base == 12, (h, target, lift, base)
            if h <= 15:
                assert total == pack(direct(h, target, stats)[0])
            if target == physical and d >= 3:
                p, q, odd, shifted = lower_sums(d, stats)
                assert linear == pack((p, 0, 0, 1 ^ q ^ odd, odd ^ shifted, shifted))
                print("aggregate", h, unpack(total, 6), "zero", base, "pure", linear,
                      "endpoint difference", change if h <= 13 else total ^ base)
            stats["panels"] += 1
    print("aggregates", dict(stats))

def span_tests():
    sizes = []
    for w in range(11, 15):
        n = 1 << w
        a = n//8+15
        back = -pow(a, -1, n) % n
        groups = {}
        state = 0
        for b in range(n):
            if b:
                k = b*back % n
                state ^= dual_values(k % 8, ((a*k+b)//n-1) % 8)
            key = affine_trace(n, a, b)
            groups.setdefault(key, []).append(state)
        assert len(groups) == 64
        for values in groups.values():
            differences = [v ^ values[0] for v in values]
            assert all(x % 32 == 0 for x in differences)
            assert binary_rank(differences) == 10
        sizes.append(min(map(len, groups.values())))
    print("full ten-bit groups", 4*64, "minimum cardinalities", sizes)


def orbit_ranks(tables):
    for h in (21, 23, 25, 27, 29, 31):
        m = 1 << (h//2)
        groups = {}
        changes = []
        examples = {}
        for rows in paired_lifts(h, prescribed(h), Counter()):
            slopes, offsets = endpoints(rows, m)
            key = tuple(affine_trace(2*m, a, b) for a, b in zip(slopes, offsets))
            start = rows[0][0]
            if h == 23 and start in (712, 876):
                examples[start] = key, pair_bytes(slopes, offsets, 2*m, tables, Counter())[0]
            if key not in groups:
                groups[key] = slopes, offsets
                continue
            previous = pair_bytes(*groups[key], 2*m, tables, Counter())[0]
            current = pair_bytes(slopes, offsets, 2*m, tables, Counter())[0]
            changes.append(selector(current ^ previous))
        rank = binary_rank(changes)
        print("prescribed key changes", h, len(changes), rank, examples)
        if h == 23:
            assert examples[712][0] == examples[876][0]
            assert (examples[712][1], examples[876][1]) == (0, 3)
        if rank == 4:
            break


# The parameters are indexed by log2(N) modulo ten.
FAMILY = ((19815, 5), (22695, 7), (24135, 4), (8487, 3), (17031, 6),
          (4935, 4), (31623, 6), (12231, 0), (2535, 1), (14055, 1))


def canonical_pair(w, z, tables, verify):
    n = 1 << w
    m = n//2
    size = m*n
    c, b0 = FAMILY[w % 10]
    u, remainder = divmod(c*n+5760, 65472)
    assert remainder == 0 and u % 8 == 6 and 0 <= u < m
    assert (c-199-32*b0) % 256 == 0
    b = b0+z*(n//8192)
    residue = b % 43648
    denom = 12*5456**2*8192
    numerator = (c*c+12*5456*c*residue)*8192+(denom//(341*8192))*19*z
    turn, margin = divmod(numerator, denom)
    if 200*min(margin, denom-margin) <= denom:
        return None
    beta = (3*b0*b0-45+turn) % 8
    offset = b+beta*n
    a = n//16-341
    carry = int(2*u >= m)
    other_u = (u+m//2) % m
    other_offset = offset+57*n//32-171+carry
    rows = [(1, u, offset, a), (1+m//2, other_u, other_offset, a+7*n)]
    slopes, offsets = endpoints(rows, m)
    key = tuple(affine_trace(n, slope, start) for slope, start in zip(slopes, offsets))
    answer = pair_bytes(slopes, offsets, n, tables, Counter())[0]
    v = u+m*b-size//2
    t = 1-size//2
    target = (6*v*v-v+second(t)) % size
    if verify:
        assert target % 4 == 1
        for r, low, initial, slope in rows:
            x = low+m*initial-size//2
            y = r-size//2
            assert (6*x*x-x+second(y)-target) % (8*size) == 0
            assert ((12*x-1)*slope+16*y+3) % (8*n) == 0
            gate = 1+((2*size-1)//3-low)//m
            assert n-gate == (size+3*low)//(3*m)
        assert answer == pack(shared_pair(rows, m, Counter()))
    return key, answer, target


def canonical_tests(tables):
    checked = []
    for w in range(30, 40):
        groups = {}
        for z in range(8192):
            if z % 256 == 0:
                continue
            record = canonical_pair(w, z, tables, False)
            if record is None:
                continue
            key, value, _ = record
            group = groups.setdefault(key, {})
            group.setdefault(value, z)
            if len(group) == 64:
                break
        else:
            raise AssertionError(w)
        for depth in (w, w+10):
            targets = set()
            for value, index in group.items():
                actual, answer, target = canonical_pair(depth, index, tables, True)
                assert actual == key and answer == value
                targets.add(target)
            assert len(targets) == 64
            assert len({t % (1 << (2*depth-14)) for t in targets}) == 1
        checked.append((z, tuple(k[-2]+8*k[-1] for k in key)))
    print("64 outputs, top 13 target bits", checked)


def timing_test(tables):
    """Charge both cuts and the extra pure answer in the byte implementation."""
    h = 23
    m = 1 << (h//2)
    start = process_time_ns()
    pairs = list(paired_lifts(h, prescribed(h), Counter()))
    print("input preparation ms", (process_time_ns()-start)/1e6)
    transform.cache_clear()
    start = process_time_ns()
    for q, p, sign in product(range(8), range(8), (-1, 1)):
        transform(q, p, sign)
    print("original construction ms", (process_time_ns()-start)/1e6)

    def original(rows, stats):
        return pack(shared_pair(rows, m, stats))

    def reduced(rows, stats):
        slopes, offsets = endpoints(rows, m)
        return pair_bytes(slopes, offsets, 2*m, tables, stats)[0]

    expected = pack((0, 1, 1, 0, 1, 0))
    for method in (original, reduced):
        times = []
        for _ in range(3):
            stats = Counter()
            total = 0
            start = process_time_ns()
            for rows in pairs:
                total ^= method(rows, stats)
            times.append((process_time_ns()-start)/1e6)
            assert total == expected
        print(method.__name__, "median CPU ms", median(times), "samples", times, dict(stats))


def cyclic_rank(bits):
    value = pack(bits)
    size = len(bits)
    twice = (value << size) | value
    mask = (1 << size)-1
    return binary_rank((twice >> i) & mask for i in range(size))


def filter_tests(m, distances):
    """Exhaust all odd common masks, charging up to a free complement per pair."""
    best = m*m
    for word in range(1 << (m-1)):
        mask = (word << 1) | (1 ^ (word.bit_count() & 1))
        partial = 0
        weights = []
        for _ in range(m):
            count = partial.bit_count()
            weights.append(min(count, m-count))
            partial ^= mask
            mask = (mask >> 1) | ((mask & 1) << (m-1))
        assert partial == (1 << m)-1 and weights[m//2] == m//2
        cost = sum(weights[k] for k in distances)
        assert cost >= m*m//16
        assert cost >= m*m//8-m*mask.bit_count()//4
        best = min(best, cost)
    print("odd masks", m, 1 << (m-1), "least residual support", best)


def translation_tests():
    stats = Counter()
    for h in (7, 9, 11, 13):
        m = 1 << (h//2)
        n = 2*m
        size = m*n
        mod = 2*size
        limit = -pow(3, -1, mod)
        back = [0]*mod
        for t in range(mod):
            back[second(t) % mod] = t

        def inverse_root(x):
            return back[(limit-6*x*x+x) % mod]

        def next_bit_sum(j):
            return sum(inverse(t, limit, 0, mod) >> (j+1) for t in range(1 << j)) % 2

        def row(slope, b):
            bend = 7 if slope % 8 == 3 else 3
            base = [slope*k+b+n*(1+bend*k*k) for k in range(n)]
            return [sum((x+q)//(2*n) for x in base) % 2 for q in range(2*n)]

        distances = set()
        total = [0]*(2*n)
        swap = 0
        for pair in paired_lifts(h, prescribed(h), Counter()):
            (_, _, b, a), (_, _, other_b, other_a) = sorted(pair)
            left = row(a, b)
            right = row(other_a, other_b)
            swapped = row(a, other_b)[0] ^ row(other_a, b)[0]
            values = [x ^ y for x, y in zip(left, right)]
            swap ^= values[0] ^ swapped
            s = -pow(a, -1, 2*n) % (2*n)
            for q, bit in enumerate(values):
                jump = s*(q+b)//n ^ s*(q+other_b)//n ^ (q+b)
                assert bit ^ values[q-1] == jump % 2
                total[q] ^= bit
                stats["jump checks"] += 1
            delta = (other_b-b) % m
            distances.add(delta)
            if delta:
                assert cyclic_rank(values) == n+2-(delta & -delta)
                stats["pair ranks"] += 1
        assert len(distances) == m//2
        assert {(k-1) % m//2 for k in distances} == set(range(m//2))
        assert swap == 1 ^ next_bit_sum(h//2)
        assert cyclic_rank(total) == n+1
        assert total[n:] == [1 ^ x for x in total[:n]]
        assert total[0] ^ total[n//2] == next_bit_sum(h-1)
        steps = [x ^ total[i-1] for i, x in enumerate(total[:n])]
        assert cyclic_rank(steps) == n
        for sign in (-1, 1):
            change = 0
            for q in range(1, n+1):
                start = -m*q if sign == 1 else m*(q-1)
                change ^= sum((inverse_root(x)+3*size//2)//size
                              for x in range(start, start+m)) % 2
                assert total[sign*q] ^ total[0] == change
                stats["shifts"] += 1
        if m <= 16:
            filter_tests(m, distances)
    print("horizontal checks", dict(stats))


if __name__ == "__main__":
    start = process_time_ns()
    tables = make_tables()
    print("construction ms", (process_time_ns()-start)/1e6)
    table_tests(tables)
    board_tests(tables)
    aggregate_tests(tables)
    span_tests()
    orbit_ranks(tables)
    canonical_tests(tables)
    timing_test(tables)
    translation_tests()
