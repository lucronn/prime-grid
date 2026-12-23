"""Matched exact readers and small probability controls for packed ranks."""

from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from decimal import Decimal as D, getcontext
from itertools import product
from math import isqrt, prod
from random import Random
from time import process_time_ns

from prime_norm_window_guarded_rows import prime


getcontext().prec = 60
L = 2**19
P_LO = D(13404079617) / 10**17 * D(".999999")
P_HI = D(13404080092) / 10**17 * D("1.000001")


def interval_hits(group, upper, length, gap, ans, panel):
    lo = bisect_left(group, upper - gap * (length - 1))
    hi = bisect_right(group, upper)
    for y in group[lo:hi]:
        ans[panel, (upper - y) // gap] += 1


def shear(config, left, right, word_bits=64, audit=None):
    a_bits, wheel, slope, offsets, length, _, _, _ = config
    base = 1 << word_bits
    mask = base - 1
    step = wheel * slope
    inverse = pow(step, -1, base)
    low_mask = (1 << a_bits) - 1

    def key(value):
        quotient = value >> a_bits
        digit = (quotient & mask) * inverse & mask
        high = (quotient - step * digit) >> word_bits
        return value & low_mask, high, digit

    panels = []
    for offset in offsets:
        shift = wheel * offset
        digit = shift * inverse & mask
        high = (shift - step * digit) >> word_bits
        panels.append((digit, (high, high + step, high + 2 * step)))
    index = defaultdict(list)
    for value in right:
        low, high, digit = key(value)
        index[low, high].append(digit)
    for group in index.values():
        group.sort()
    ans = Counter()
    for value in left:
        low, high, digit = key(value)
        for j, (start, shifts) in enumerate(panels):
            end = digit - start
            carry = int(end < 0)
            if carry:
                end += base
            group = index.get((low, high - shifts[carry]), ())
            interval_hits(group, end, length, 1, ans, j)
            if audit is not None:
                audit["ranges"] += 1
                audit[carry] += 1
            if end < length - 1:
                group = index.get((low, high - shifts[carry + 1]), ())
                interval_hits(group, end + base, length, 1, ans, j)
                if audit is not None:
                    audit["ranges"] += 1
                    audit[carry + 1] += 1
                    audit["lost carry"] += len(group[bisect_left(group, end + base - length + 1):])
    return ans


def centered(config, left, right):
    a_bits, wheel, slope, offsets, length, _, _, period = config
    inverse = pow(wheel * slope, -1, period)
    top = period >> a_bits
    mask = (1 << a_bits) - 1
    inverse_slope = inverse * wheel & (top - 1)
    shift = [(inverse_slope * a) & (top - 1) for a in offsets]
    index = defaultdict(list)
    for v in right:
        tag = inverse * v & (period - 1)
        index[tag & mask].append(tag >> a_bits)
    for group in index.values():
        group.sort()
    ans = Counter()
    for v in left:
        tag = inverse * v & (period - 1)
        group = index.get(tag & mask, ())
        digit = tag >> a_bits
        for j, start in enumerate(shift):
            end = (digit - start) & (top - 1)
            interval_hits(group, end, length, 1, ans, j)
            if end < length - 1:
                interval_hits(group, end + top, length, 1, ans, j)
    return ans


def two_band(config, left, right):
    a_bits, wheel, slope, offsets, length, q, radix, period = config
    dilation = q * pow(wheel, -1, period) & (period - 1)
    upper = (period >> a_bits) // radix
    h, g = divmod(q * slope, radix)
    low_mask = (1 << a_bits) - 1
    shift = [divmod(q * a, radix) for a in offsets]
    assert all(c + (length - 1) * g < radix and d + (length - 1) * h < upper
               for d, c in shift)

    def split(v):
        value = dilation * v & (period - 1)
        top = value >> a_bits
        return value & low_mask, top & (radix - 1), top >> (radix.bit_length() - 1)

    index = defaultdict(list)
    for v in right:
        low, middle, top = split(v)
        index[low, middle % g, h * middle - g * top].append(middle)
    for group in index.values():
        group.sort()
    ans = Counter()
    for v in left:
        low, middle, top = split(v)
        for j, (d, c) in enumerate(shift):
            end = middle - c
            for borrow in range(int(end < 0), 1 + int(end < (length - 1) * g)):
                u = end + borrow * radix
                high = top - d - borrow
                for wrap in range(int(high < 0), 1 + int(high < (length - 1) * h)):
                    target = high + wrap * upper
                    group = index.get((low, u % g, h * u - g * target), ())
                    interval_hits(group, u, length, g, ans, j)
    return ans


def direct(config, left, right):
    a_bits, wheel, slope, offsets, length, _, _, _ = config
    lookup = defaultdict(list)
    unit = wheel << a_bits
    for j, offset in enumerate(offsets):
        next_rank, residue = divmod(offset, slope)
        lookup[residue].append((next_rank, j))
    ans = Counter()
    for x, y in product(left, right):
        value, rem = divmod(x - y, unit)
        if rem == 0:
            rank, residue = divmod(value, slope)
            for first, panel in lookup[residue]:
                if 0 <= rank - first < length:
                    ans[panel, rank - first] += 1
    return ans


def arm(result, size, length):
    output = []
    for j in (0, size):
        parity = address = 0
        for (panel, rank), count in result.items():
            if j <= panel < j + size and count % 2:
                parity ^= 1
                address ^= (panel - j) * length + rank
        output.append((parity, address))
    return output


def tiny():
    stats = Counter()
    for shaped in (False, True):
        for w0, v in product((1, 2, 3, 4), (0, 7, 13)):
            length, panels, radix = 4, 4, 16
            scale = length * panels
            slope = 1 + scale * w0 if shaped else 1 + 2 * w0
            offsets = [j * length * slope + scale * (1 + j % 2) if shaped else
                       (7 * j + w0) % 15 + 1 for j in range(panels)]
            config = (1, 5, slope, offsets, length, 3, radix, 2**16)
            left = [2 * x * x + x - 17 - 10 * v for x in range(-100, 101)]
            right = [-9 * z * z + 2 * z for z in range(-55, 56)]
            want = direct(config, left, right)
            before = stats["ranges"]
            got = shear(config, left, right, 4, stats)
            assert want == got == centered(config, left, right)
            assert arm(want, 2, length) == arm(got, 2, length)
            if shaped:
                assert stats["ranges"] - before == len(left) * panels + sum(
                    1 for x in left if ((x // 2) * 13 % 4) != 3)
            stats["signed panels"] += panels
            stats["sites"] += sum(got.values())
            stats["cancellations"] += sum(count // 2 for count in got.values())
            stats["zero rank"] += sum(v for (j, i), v in got.items() if j % 2 == 0 and i == 0)
    print("signed controls", dict(stats))
    # Force b=15 and ranks beyond the first carry on the 16-point digit.
    config = (1, 5, 1, [15], 4, 3, 16, 2**16)
    left = [10 * i for i in range(16)]
    right = [v - 10 * (15 + i) for v in left for i in range(4)]
    right += [v + 1 for v in right]
    assert shear(config, left, right, 4, stats) == direct(config, left, right)
    assert all(stats[j] for j in (0, 1, 2, "lost carry", "zero rank"))
    print("second carry ranges, lost hits without split", stats[2], stats["lost carry"])


def synthetic(bits, rng):
    period = 2**(bits - 4)
    radix = 2**(bits // 2)
    a_bits = bits // 3 - 2
    wheel = rng.getrandbits(bits // 7) | 1 | (1 << (bits // 7 - 1))
    q = rng.randrange(2**61 + 1, 2**62, 2)
    while not prime(q):
        q = rng.randrange(2**61 + 1, 2**62, 2)

    def draw():
        h = 1 + rng.randrange((q - 1) // 2) + rng.randrange((q + 1) // 2)
        return (h * radix + rng.randrange(q)) // q

    slope = 3 + 2 * draw()
    offsets = [1 + draw() for _ in range(16)]
    config = (a_bits, wheel, slope, offsets, L, q, radix, period)
    base = 2**bits // 72 + (wheel << a_bits) * rng.randrange(radix * 2**21)
    left, right = [], []
    for j, off in enumerate(offsets):
        for i in (j % 2 * (L - 1), rng.randrange(L)):
            target = base + (wheel << a_bits) * (off + i * slope)
            assert 0 < target < period // 2
            f = rng.randrange(target)
            left.append(f - base)
            right.append(f - target)
    right += right[:8] + [-rng.randrange(period // 2) for _ in range(24)]
    return config, left, right


def timing():
    rng = Random(20261223)
    readers = (two_band, centered, shear)
    for bits in (2048, 8192):
        cpu = Counter()
        wins = Counter()
        for j in range(12):
            args = synthetic(bits, rng)
            want = direct(*args)
            elapsed = {}
            for read in readers if j % 2 == 0 else readers[::-1]:
                start = process_time_ns()
                got = read(*args)
                elapsed[read] = process_time_ns() - start
                cpu[read.__name__] += elapsed[read]
                assert want == got and sum(got.values()) >= 40
            for read in readers[:2]:
                wins[read.__name__] += int(elapsed[shear] < elapsed[read])
        print("matched bits, CPU ns, shear wins", bits, dict(cpu), dict(wins))


def conditional_controls():
    """Test the heterogeneous-panel inequality before averaging over the seed."""
    rng = Random(20261224)
    x, floor = float(L * P_LO), float(L * P_LO) - .01
    derivative = [(1 - 8 * x) * (1 - x)**6 - (1 - 2 * x)**7 * 8 * x * (1 - x)**7,
                  (1 - 8 * x) * (1 - x)**6 * (1 + (1 - 2 * x)**8) / 2]
    penalty = 15 + 25 + 1 / (4 * (.5 - x))
    charge = [(1 - floor)**7, (1 - floor)**7 * (1 + (1 - 2 * floor)**8) / 2]
    def success(laws):
        singleton = []
        for group in (laws[:8], laws[8:]):
            singleton.append(sum(row[1] * prod(other[0] for j, other in enumerate(group) if i != j)
                                 for i, row in enumerate(group)))
        even = (1 + prod(1 - 2 * (row[1] + row[3]) for row in laws[:8])) / 2
        return singleton[0] + singleton[1] * even
    baseline = success([(1 - x, x, 0, 0)] * 16)
    clipped = distinct = positive = 0
    for trial in range(512):
        laws = []
        moved = []
        rhs = baseline
        tv = 0
        for i in range(16):
            one = rng.uniform(.054, .081) if trial % 4 else rng.uniform(.001, .8)
            two, three = rng.uniform(0, .001), rng.uniform(0, .0001)
            empty = 1 - one - two - three
            mean, pair = one + 2 * two + 3 * three, 2 * two + 6 * three
            laws.append((empty, one, two, three))
            rhs += derivative[i // 8] * (mean - x) - penalty * (mean - x)**2 - charge[i // 8] * pair
            if mean < floor:
                one += floor - mean
                empty -= floor - mean
            if mean > .5:
                one, two, three = (v * .5 / mean for v in (one, two, three))
                empty = 1 - one - two - three
            moved.append((empty, one, two, three))
            tv += sum(abs(y - z) for y, z in zip(laws[-1], moved[-1])) / 2
            clipped += int(laws[-1] != moved[-1])
        actual = success(laws)
        assert actual + 1e-12 >= rhs
        assert abs(actual - success(moved)) <= tv + 1e-12
        distinct += int(abs(success([laws[0]] * 16) - actual) > 1e-8)
        positive += int(rhs > 0)
    assert min(clipped, distinct, positive) > 0
    print("clipped panel laws, common-law mismatches, positive bounds", clipped, distinct, positive)


def probability():
    x = L * P_LO
    k = 16 * L
    debit = D(".002002") + k * D(13404080092) / 10**17 / 2**23 + D(2)**-59 + D(2)**-259

    def multiplier(t):
        return 4 * (1 - t)**7 * (3 + (1 - 2 * t)**8)

    one = 8 * x * (1 - x)**7
    derivative_a = (1 - 8 * x) * (1 - x)**6 - (1 - 2 * x)**7 * one
    derivative_b = (1 - 8 * x) * (1 - x)**6 * (1 + (1 - 2 * x)**8) / 2
    assert 0 < derivative_a < 1 and 0 < derivative_b < 1
    enlarged = P_HI * (1 + D(2)**-65)
    full = k * P_LO * multiplier(L * P_HI) / 16 - multiplier(L * P_HI) * L * (L - 1) * enlarged * P_HI
    print("uniform floor", full - debit)
    for b in (60, 61, 62):
        q0 = D(2)**b
        count = 2 * q0 / (2 * q0).ln() - D("1.25506") * q0 / q0.ln()
        factor = D("1.00001") * ((166096532 + b + 1) // b) / count
        delta1, delta2 = 2 * factor + 5 / q0, 2 * factor.sqrt() + 5 / q0
        rms = L * (P_HI - P_LO + delta2 * enlarged.sqrt())
        pair = L * (L - 1) * enlarged * (P_HI + delta1)
        def score(t):
            coeff = 15 + 1 / (4 * t) + 1 / (4 * (D(".5") - x))
            return x * multiplier(x) - 16 * coeff * rms**2 - multiplier(x - t) * pair - debit
        best = max((score(D(k) / 10000), k) for k in range(1, 701))
        print("bits, best grid floor, t*10000, fixed .01", b, best, score(D(".01")))
        if b == 61:
            assert score(D(".01")) > D(".50493")
    overlap = D(120) * (2 * L - 1) / D(2)**60
    print("overlap ceiling and expected ranges", overlap, 16 + D(16) * (L - 1) / D(2)**64)


if __name__ == "__main__":
    probability()
    conditional_controls()
    tiny()
    timing()
