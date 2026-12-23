"""Pooled impulse profiles, exact shift filters and short-rectangle moments."""

from collections import Counter
from fractions import Fraction as Fr
from functools import reduce
from itertools import product
from math import gcd, isqrt
from operator import xor
from random import Random

import numpy as np
from flint import fmpz

from pell import floor_sum
from prime_norm_half_lottery_carries import centered, two_part
from prime_norm_half_lottery_euler import LOW, HIGH, log_bounds
from prime_norm_half_lottery_orbits import first, second, inverse, sites
from prime_norm_half_lottery_relabel import binary_rank
from prime_norm_half_lottery_strands import extrema, outward


SIGNS = tuple(product((1, -1), repeat=2))


def addresses(size, target, branch):
    data = []
    for s in range(-size//2, size//2):
        r = centered(inverse(s, target, branch, size), size)
        constant, rem = divmod(first(r, branch)+second(s)-target, size)
        assert rem == 0
        data.append((constant, 12*r+6*branch-1, 16*s+3))
    return data


def profile(data, size, period, x, y):
    """A bit per start. Equal exponents cancel over F2."""
    quadratic = size*(6*x*x+8*y*y)
    result = 0
    for constant, p, v in data:
        result ^= 1 << ((constant+p*x+v*y+quadratic) % period)
    return result


def direct_profile(size, target, period, x, y):
    result = 0
    for e, r, s in product((0, 1), range(-size//2, size//2), range(-size//2, size//2)):
        value = first(r+size*x, e)+second(s+size*y)-target
        if value % size == 0:
            result ^= 1 << ((value//size) % period)
    return result


def rotate(word, length, step):
    step %= length
    return ((word << step) | (word >> (length-step))) & ((1 << length)-1)


def order(word, length):
    """Multiplicity at one via z^(length/2)+1 = (z+1)^(length/2)."""
    value = 0
    while length > 1:
        length //= 2
        low = word & ((1 << length)-1)
        high = word >> length
        if low == high:
            value += length
            word = low
        else:
            word = high ^ low
    return value+int(word == 0)


def complement(data, size, period, x, y):
    """Directly evaluate the two residue/bit tests for every start, no stencil."""
    result = 0
    for a in range(period):
        value = 0
        for constant, p, v in data:
            start = constant+p*x+v*y
            inv = pow(p, -1, period)
            for i in (0, 1):
                idx = (a-start-i*(p+v))*inv % period
                value ^= idx % 4 == 0 and idx < period//2
        result |= value << a
    return result


def clipped_rotation(offset, slope, width, period, stats):
    """Count low-quarter and high-half passes on one modular progression."""
    low_modulus = 4*width
    modulus = width*period
    limit = isqrt(width-1)+1
    error, stride = min((abs(centered(slope*d, low_modulus)), d)
                        for d in range(1, limit+1))
    assert 0 < error and error*limit <= low_modulus
    if slope*stride % low_modulus != error:
        stride = -stride
    total = 0
    for residue in range(abs(stride)):
        count = 1+(width-1-residue)//abs(stride)
        start = residue if stride > 0 else residue-(count-1)*stride
        high = offset+slope*start
        low = high % low_modulus
        last = (low+(count-1)*error)//low_modulus
        stats["wraps"] += last
        for block in range(last+1):
            distance = block*low_modulus-low
            first_index = max(0, (distance+error-1)//error)
            end = min(count, (distance+width+error-1)//error)
            if first_index >= end:
                continue
            stats["intervals"] += 1
            step = slope*stride
            base = high+step*first_index
            total += floor_sum(end-first_index, modulus, step, base)
            total -= floor_sum(end-first_index, modulus, step, base-modulus//2)
    return total


def tap_rotation(offset, slope, width, period):
    """Count each allowed output interval separately for a short stencil."""
    total = 0
    modulus = width*period
    for k in range(period//8):
        base = offset-4*width*k
        total += floor_sum(width, modulus, slope, base)
        total -= floor_sum(width, modulus, slope, base-width)
    return total


def grouped_count(size, period, target, e, x, y, stats):
    """Count one diagonal endpoint, before parity, after a shorter root lift."""
    root_size = 1 << ((size.bit_length()+period.bit_length()-2)//2)
    width = size//root_size
    modulus = width*period
    assert 2*root_size**2 % (size*period) == 0
    left = size*x-size//2
    bottom = size*y-size//2
    total = 0
    for t in range(bottom, bottom+root_size):
        v = left+(inverse(t, target, e, root_size)-left) % root_size
        carry, rem = divmod(first(v, e)+second(t)-target, root_size)
        assert rem == 0
        unit = pow(12*v+6*e-1, -1, modulus)
        offset = -carry*unit % modulus
        slope = -(16*t+3)*unit % modulus
        if period//8 <= isqrt(width):
            total += tap_rotation(offset, slope, width, period)
            stats["tap intervals"] += period//8
        else:
            total += clipped_rotation(offset, slope, width, period, stats)
    stats["groups"] += root_size
    return total


def grouped_checks():
    rng = Random(178)
    stats = Counter()
    for width, period in product((1, 2, 4, 8, 16, 32, 64, 128), (8, 16, 64)):
        modulus = width*period
        for _ in range(64):
            offset = rng.randrange(modulus)
            slope = rng.randrange(1, modulus, 2)
            direct = sum(value % (4*width) < width and value % modulus < modulus//2
                         for value in (offset+slope*j for j in range(width)))
            assert clipped_rotation(offset, slope, width, period, stats) == direct
            assert tap_rotation(offset, slope, width, period) == direct
            stats["rotations"] += 1
    print("clips", dict(stats))
    stats.clear()
    for h in range(3, 14):
        size = 1 << h
        target = (size//2-1)//3 if h % 2 else rng.randrange(size)
        data = [addresses(size, target, e) for e in (0, 1)]
        for bits in range(3, h+2):
            period = 1 << bits
            x, y = rng.randrange(-6, 7), rng.randrange(-6, 7)
            a = rng.randrange(period//2)
            parities = []
            for start in (a, a+period//2):
                total = 0
                for e, i in product((0, 1), repeat=2):
                    count = grouped_count(size, period, target+size*start, e, x+i, y+i, stats)
                    direct = 0
                    for d, p, v in data[e]:
                        index = (start-d-p*(x+i)-v*(y+i))*pow(p, -1, period) % period
                        direct += index % 4 == 0 and index < period//2
                    assert count == direct
                    stats["panels"] += 1
                    stats["direct"] += size
                    total += count
                parities.append(total % 2)
            if h % 2:
                assert parities[0] != parities[1]
                stats["complements"] += 1
    print("grouped", dict(stats))


def row_checks(data, size, period, stats):
    x, y = 2, 3
    rows = [profile(data, size, period, x+j, y)
            ^ profile(data, size, period, x+j+1, y+1) for j in range(period)]
    assert binary_rank(rows[:period-3]) == period-3
    assert binary_rank(rows) == period-3
    half = period//2
    answer = reduce(xor, rows[:half:4])
    assert answer ^ rotate(answer, period, half) == (1 << period)-1
    adjacent = reduce(xor, rows[1:half:4])
    assert ((answer ^ adjacent) & ((1 << half)-1)).bit_count() % 2
    if period <= 16:
        minimum = half
        for taps in range(1 << half):
            word = reduce(xor, (rows[j] for j in range(half) if (taps >> j) & 1), 0)
            if word ^ rotate(word, period, half) == (1 << period)-1:
                minimum = min(minimum, taps.bit_count())
        assert minimum == period//8
        stats["minimal stencils"] += 1
    if period <= 64:
        assert answer == complement(data, size, period, x, y)
    while rows:
        j = period-len(rows)
        assert order(rows[0], period) == min(period, j+3)
        if j == half-4:
            assert rows[0] == answer
        rows = [a ^ b for a, b in zip(rows, rows[1:])]
        stats["difference orders"] += 1
    stats["full row ranks"] += 1
    stats["paired starts"] += half
    return answer


def folded_checks(data, size, stats):
    period = 2*size

    def fold(x, y):
        return reduce(xor, (profile(data, size, period, a*x, b*y) for a, b in SIGNS))

    for x, y in product((2, 6), (3, 7)):
        pooled = fold(x, y) ^ fold(x-1, y-1)
        assert order(pooled, period) == 11
        stats["folded order 11"] += 1
    values = [fold(k, k+1) for k in range(1, min(35, size//2+2))]
    values = [a ^ b for a, b in zip(values, values[1:])]
    j = 0
    while len(values) >= 3:
        j += 1
        values = [a ^ b for a, b in zip(values, values[2:])]
        for value in values:
            assert order(value, period) == min(4*j+7, period)
            stats["symmetric orders"] += 1


def rank_checks():
    stats = Counter()
    for h in (3, 5, 7, 9):
        size = 2**h
        target = (size//2-1)//3
        data = []
        for e in (0, 1):
            branch = addresses(size, target, e)
            data += branch
            assert sum(c for c, p, v in branch) % 2 == 1
            for parity in (0, 1):
                subtotal = sum(c for c, p, v in branch if ((p+1-6*e)//12) % 2 == parity)
                assert subtotal % 2 == parity
        for period in (2*size, 8*size):
            base = profile(data, size, period, 2, 3)
            if h <= 7:
                assert base == direct_profile(size, target, period, 2, 3)
            for u, v in product((-3, -1, 1, 3), repeat=2):
                for j in sorted(set(range(1, 9)) | {size, period//2}):
                    word = base ^ profile(data, size, period, 2+u*j, 3+v*j)
                    degree = min(period, 1+2*two_part(j))
                    assert order(word, period) == degree
                    stats["shifts"] += 1
                    stats["zero shifts"] += word == 0
                    if period <= 256:
                        assert binary_rank(rotate(word, period, i) for i in range(period)) == period-degree
                        stats["cyclic ranks"] += 1
        previous = None
        for bits in range(3, h+2):
            period = 2**bits
            current = row_checks(data, size, period, stats)
            if previous is not None:
                assert current ^ rotate(current, period, -period//4) == previous | (previous << (period//2))
                stats["quarter recurrences"] += 1
            previous = current
        folded_checks(data, size, stats)
    print("rank", dict(stats))


def shifted(data, size, signs, shift):
    u, v = shift
    sx, sy = signs
    return [(d+p*u+r*v+size*(6*u*u+8*v*v), sx*(p+12*size*u), sy*(r+16*size*v))
            for d, p, r in data]


def rotation_count(first_row, second_row, period, stride, left, bottom, side, stats):
    """Eliminate one coordinate, then count a clipped modular rotation by floors."""
    d, p, r = first_row
    other, a, b = second_row
    a, b = a-p, b-r
    scale = gcd(a, b, period)
    if (d-other) % scale:
        stats["ineligible"] += 1
        return 0
    if scale == period:
        stats["coincident"] += 1
        return side**2//stride
    modulus = period//scale
    a, b = a//scale, b//scale
    if a % 2 == 0:
        a, b, p, r = b, a, r, p
        left, bottom = bottom, left
    inv = pow(a, -1, modulus)
    slope = -b*inv % modulus
    offset = (d-other)//scale*inv % modulus
    small = min(modulus, stride)
    common = gcd(p*slope+r, small)
    if common > 1:
        stats["nonunit pivot"] += 1
    if (d+p*offset) % common:
        return 0
    step = small//common
    residue = -(d+p*offset)//common*pow((p*slope+r)//common, -1, step) % step
    y0 = bottom+(residue-bottom) % step
    count = side//step
    if modulus <= stride:
        stats["short period"] += 1
        return count*(side//stride)
    stats["rotations"] += 1
    start = left-1-offset-slope*y0
    return (floor_sum(count, modulus, -slope*step, start+side)
            - floor_sum(count, modulus, -slope*step, start))


def buckets(data, coords, period, stride):
    """Flatten the cell and actual start into one bucket for each low input."""
    x, y = coords
    rows = np.array(data, dtype=np.int64)
    values = (rows[:, 0, None]+rows[:, 1, None]*x+rows[:, 2, None]*y) % period
    # The removed common quadratic is divisible by stride and permutes starts at each cell.
    keys = values//stride+np.arange(x.size)*(period//stride)
    return keys, values % stride == 0


def moment_checks():
    stats = Counter()
    rng = Random(178)
    for size, target, factor in product((8, 16, 32), (1, 13), (2, 8)):
        data = [addresses(size, target, e) for e in (0, 1)]
        period = factor*size
        for stride, side in product((1, size//4), (size//2, 2*size)):
            left, bottom = rng.randint(-size, size), rng.randint(-size, size)
            grid = np.indices((side, side)).reshape(2, -1)
            coords = grid[0]+left, grid[1]+bottom
            arg = period, stride, left, bottom, side
            key, keep = buckets(data[0], coords, period, stride)
            table = np.bincount(key[keep], minlength=side*side*(period//stride))
            assert table.sum() == size*side*side//stride
            stats["single profiles"] += table.size
            for e, signs in product((0, 1), SIGNS):
                shift = rng.choice(((0, 0), (1, 0), (0, 2), (-1, -1), (2, -3)))
                right = shifted(data[e], size, signs, shift)
                keys, valid = buckets(right, coords, period, stride)
                expected = table[keys[valid]].sum()
                rows = [[rotation_count(a, b, *arg, stats) for b in right] for a in data[0]]
                assert sum(map(sum, rows)) == expected
                stats["coincidences"] += int(expected)
                stats["pair equations"] += size**2
                stats["panels"] += 1
                if size == 8 or side == size//2:
                    for i, j in product(range(size), repeat=2):
                        count = np.count_nonzero(keep[i] & valid[j] & (key[i] == keys[j]))
                        assert count == rows[i][j]
                        stats["individual"] += 1
            for delta in (0, 1, 2, 3):
                right = shifted(data[0], size, (1, 1), (delta, delta))
                keys, valid = buckets(right, coords, period, stride)
                other = np.bincount(keys[valid], minlength=table.size)
                observed = int(np.count_nonzero((table ^ other) & 1))
                stats["diagonal changes"] += observed
                if delta == 0:
                    assert observed == 0
                if side == 2*size and factor == 2 and stride == 1:
                    stats["complete cells"] += table.size
                    stats["complete odd"] += int(np.count_nonzero(table & 1))
    print("moments", dict(stats))


def pooled_histogram(target, size, e, points, modulus):
    x, y = np.array(points).T
    result = np.zeros(len(points), dtype=np.int64)
    for d, p, v in addresses(size, target, e):
        high = d+p*x+v*y+size*(6*x*x+8*y*y)
        result += (high % modulus) == 0
    return result


def disk_checks():
    stats = Counter()
    rng = Random(178)
    for size, radius in product((8, 16, 32, 64), (8, 16, 32)):
        target = 49*(size*radius)**2//16+rng.randrange(size**2)
        box = range(-radius, radius+1)
        points = list(product(box, repeat=2))
        for q in (1, 3, 6):
            period = size << q
            total = Counter()
            differences = {step: Counter() for step in (1, 2, 4)}
            edges = Counter()
            for e in (0, 1):
                values = pooled_histogram(target, size, e, points, period)
                disk = {(x, y) for x, y in points
                        if extrema(6, 6*e-1, e, x, size)[0]+extrema(8, 3, 0, y, size)[0] <= target}
                count = dict(zip(points, map(int, values)))
                for x, y in rng.sample(points, 8):
                    direct = 0
                    for low in range(-size//2, size//2):
                        t = y*size+low
                        root = inverse(t, target, e, size*period)
                        v = x*size+centered(root, size)
                        direct += (first(v, e)+second(t)-target) % (size*period) == 0
                    assert direct == count[x, y]
                    stats["independent cells"] += 1
                for x, y in disk:
                    total[x, y] += count[x, y]
                    for step, changed in differences.items():
                        ox = x+step*(outward(x)-x)
                        oy = y+step*(outward(y)-y)
                        changed[x, y] += count[x, y]
                        if (ox, oy) in disk:
                            changed[ox, oy] -= count[x, y]
                        else:
                            edges[step] += count[x, y]
            for step, changed in differences.items():
                assert sum(changed.values()) == edges[step]
                stats[f"bulk odd step {step}"] += sum(v % 2 for v in changed.values())
                stats[f"boundary step {step}"] += sum(changed.values())
            for x, y in product(range(2, radius//4+1), repeat=2):
                def fold(i, j):
                    return sum(total[sx*i, sy*j] for sx, sy in SIGNS)
                a, b = fold(x, y), fold(x-1, y-1)
                stats["folded differences"] += 1
                stats["folded odd"] += (a-b) % 2
                stats["folded signed nonzero"] += a != b
                stats["folded singleton"] += a == 1 and not b
                stats["folded cancellation"] += (a > 0 or b > 0) and a == b
    print("disk", dict(stats))


def spacing_checks():
    stats = Counter()
    for size, radius, offset in product((8, 16, 32), (256, 512), (0, 13, 47, 516)):
        scale = size*radius
        step = 128*size*scale
        target = 49*scale**2//16+offset
        for n in range(1, radius//128+1):
            value = target-n*step
            prime = bool(fmpz(96*value+31).is_prime())
            points = list(sites(value))
            assert not prime or len(points) == 1
            stats["labels"] += 1
            stats["primes"] += prime
            for v, t, e in points:
                i = abs((v+size//2)//size)
                j = abs((t+size//2)//size)
                if min(i, j) < 3:
                    stats["axis exclusions"] += 1
                    continue
                for dx, dy in product((-1, 0, 1), repeat=2):
                    group = [(sx*(i+dx), sy*(j+dy)) for sx, sy in SIGNS]
                    expected = sum(((x+size//2)//size, (y+size//2)//size) in group
                                   for x, y, branch in points)
                    hits = doubled = 0
                    for branch in (0, 1):
                        hits += int(pooled_histogram(target, size, branch, group, step//size).sum())
                        doubled += int(pooled_histogram(target, size, branch, group, 2*step//size).sum())
                        for x, y in group:
                            minimum = (extrema(6, 6*branch-1, branch, x, size)[0]
                                       +extrema(8, 3, 0, y, size)[0])
                            assert minimum <= target
                    assert hits == expected and 2*doubled-hits == (-1)**n*expected
                    if prime:
                        assert hits == int(dx == dy == 0)
                    stats["pooled checks"] += 1
                stats["sites"] += 1
                stats["isolated primes"] += prime
    print("spacing", dict(stats))


def physical_checks():
    length = 166_096_399
    lo, _ = log_bounds(Fr(2))
    # At most 2^46 competitors per chosen branch and sign, before any cancellation.
    assert 8*(2*2**20+1)**2 < 2**46
    assert 21*8 < 2**8
    assert 34+46+34+3-200 < -80
    eps = Fr(1, 2**90)
    var = Fr(1, 2)+16*eps
    change = (Fr(1, 4)-eps-var/(var+4))/15-eps
    assert change > Fr(".00925")
    print("first change", float(change))
    for b, h in ((110_730_997, 110_730_560), (166_096_015, 83_048_100)):
        rho = length-h
        w = b-h
        assert 0 <= w < min(h, rho-3)
        assert 2*rho-21 >= 221
        assert 1+Fr(7, 10)*(h+221) < 2**27
        assert h+1 < 2**28
        first_error = 3*h-2*length+68+2*221
        pair_error = 2*h+b-2*length+6+54+12+28+220
        assert first_error < -600 and pair_error < -260
        assert 2*h+b-2*length+6+54+12+28+1 < -470
        assert 4*h < 2**30 and 2*(1+2*w) < 2**30
        assert 22-h+220 < -260
        assert (h//12)-20-4*28 > 4_600_000
        print("short square", h, "error exponents", first_error, pair_error,
              "singleton exponent", 2*(rho-3)-220-2)

        rho = length-b
        bits = 2*length-21-b
        s = rho-4
        assert 3 <= s <= min(b, bits-2*(length-110_730_990)-8_388_631-128)
        assert 2*rho-b+6 < -180
        assert rho >= 384 and rho-132 >= 252
        assert bits-36 >= length+120 and 2*length-17 >= length+b+121
        assert 401280*96 > 288*2**17
        assert 4*(2**23+1)*3*2**21 < 2**49
        assert 19+28-120 == -73
        level = bits//2-110
        reciprocal = Fr(1, 2**252)
        within = 18*Fr("1.12")*(1+Fr(1, 2**190))/(level*lo)**2
        cross = HIGH**2*(1+Fr("106.325")*reciprocal)+Fr(1, 2**200)
        excess = (HIGH*reciprocal+within+1023*cross)/(1024*LOW**2)-1
        success = 1-2*excess/(excess+Fr(15, 16)**2)-64*Fr(1, 2**335)/LOW-Fr(1, 2**73)
        assert success > Fr(".925") and 1024*LOW/32 > Fr(1, 2**22)
        root_bits = (b+s)//2
        print("last bits", b, "s", s, "stencil exponent", s-3,
              "base groups", root_bits, "elementary exponent", root_bits+min(s-3, (b-root_bits)/2),
              "spacing exponent", rho-154, "joint success", float(success))


if __name__ == "__main__":
    rank_checks()
    moment_checks()
    disk_checks()
    spacing_checks()
    grouped_checks()
    physical_checks()
