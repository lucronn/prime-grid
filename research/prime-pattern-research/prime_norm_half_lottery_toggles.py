"""Odd carries and diagonal bin parities with exact modular control panels."""

from collections import Counter
from itertools import islice, product

import numpy as np

from pell import floor_sum
from prime_norm_half_lottery_doubling import low_roots, reverse_word
from prime_norm_half_lottery_hasse import pascal
from prime_norm_half_lottery_lifts import rotation
from prime_norm_half_lottery_orbits import first, second
from prime_norm_half_lottery_pool import binary_rank, grouped_count, order, rotate
from prime_norm_half_lottery_prefixes import high_sum


def packed(bits):
    return int.from_bytes(np.packbits(bits, bitorder="little").tobytes(), "little")


def centered_masks(size):
    inputs = np.arange(-size//2, size//2, dtype=np.int64)
    masks = []
    for image in (first(inputs, 0), -second(inputs)):
        high, low = np.divmod(image+size//2, size)
        mask = np.zeros(size, dtype=np.int64)
        mask[low] = high % 2
        masks.append(mask)
    return masks


def overlap_tests():
    stats = Counter()
    previous = None
    for h in range(3, 11):
        size = 1 << h
        half = size//2
        a, b = centered_masks(size)
        i = np.arange(size)
        anti = np.concatenate((b, 1-b))
        overlap = []
        lookup = np.empty(4*size, dtype=np.int64)
        v = np.arange(-2*size, 2*size, dtype=np.int64)
        lookup[first(v, 0) % (4*size)] = v
        g = second(i-half)
        examples = {}
        collision = None
        for target in range(size):
            moved = anti[(i-target) % (2*size)]
            intersection = int(a @ moved)
            total = int(a.sum()+moved.sum())-2*intersection
            lifts = lookup[(target-g) % (4*size)]
            x = ((lifts+half)//size) % 4
            assert total == int((x % 2).sum())
            assert np.array_equal((x % 2)[np.argsort((target-g+half) % size)], a ^ moved)
            first_sum = high_sum(h, 0, 0, target, 0, 0, 0, 2)
            assert first_sum == x.sum() % 4
            bit = int(((x+1)//2).sum() % 2)
            assert bit == (total+first_sum)//2 % 2
            overlap.append(intersection % 2)
            stats["panels"] += 1
            stats["addresses"] += size
            if target % 4 == 1:
                key = int(a.sum()), int(moved.sum()), first_sum
                if key in examples and examples[key][1] != bit:
                    collision = collision or (examples[key], (target, bit), key)
                    stats["different bits"] += 1
                else:
                    examples[key] = (target, bit)
        word = np.array(overlap)
        assert order(packed(a), size) == 1
        assert order(packed(word), size) == 0
        if previous:
            old_a, old_b, old_word = previous
            assert np.array_equal(a[:half] ^ a[half:], old_a)
            assert np.array_equal(b[:half] ^ b[half:], old_b)
            parity = int(a[:half].sum() % 2)
            assert parity == (1+old_a.sum()//2) % 2
            assert np.array_equal(word[:half] ^ word[half:], old_word ^ parity)
            stats["recurrences"] += half
        previous = a, b, word
        if h >= 5:
            length = size//4
            ranks = [length-order(packed(word[j::4]), length) for j in range(4)]
            assert ranks == [length, length-5, length-1, length-4]
            stats["decimations"] += 4
        if collision and not stats["first collision depth"]:
            stats["first collision depth"] = h
            print("same marginal data", h, collision)
    print("intersection", dict(stats))


def affine_count(width, slope, offset):
    """Number of odd quotients modulo four from one Euclidean floor sum."""
    slope %= 2*width
    offset %= 2*width
    half = (slope-1)//2
    zero = half if (width.bit_length()-1) % 2 == 0 else -half**2
    back = -pow(slope, -1, 2*width)
    return (zero-offset+2*floor_sum(offset, width, back, back)) % 4


def affine_tests():
    stats = Counter()
    for width in (4, 8, 16, 32, 64):
        y = np.arange(width)
        for slope in range(1, 2*width, 2):
            for offset in range(2*width):
                actual = int((((slope*y+offset)//width) % 2).sum())
                assert affine_count(width, slope, offset) == actual % 4
                stats["affine"] += 1
    print("one floor sum", dict(stats))


def marginal(size, quadratic, linear, constant):
    valuation = (quadratic & -quadratic).bit_length()-1
    step = 1 << ((size.bit_length()-1-valuation)//2)
    width = size//step
    slopes = set()
    total = 0
    for t in range(-size//2, -size//2+step):
        offset = (quadratic*t*t+linear*t+constant+size//2)//step
        slope = 2*quadratic*t+linear+quadratic*step
        slopes.add(slope % (2*width))
        total += affine_count(width, slope, offset)
    assert len(slopes) == step
    return total % 4


def calibrate(h, target, stats):
    """A single initial lift, then one conic rotation per prefix."""
    size = 1 << h
    step = 1 << ((h-1)//2)
    width = size//step
    assert width == 2*step and step >= 4 and target % 2
    total = [0]*6
    odd = 0
    triangle = 0
    factor_count = 0
    original_sign = 0
    signature = np.zeros(width, dtype=np.uint8) if h <= 11 else None
    stats["initial lifts"] += 1
    for root, t in islice(rotation(target, 2*step), step):
        initial, low = divmod(root+size//2, step)
        slope = -(16*t+3)*pow(12*root-1, -1, 8*width) % (8*width)
        bend = 3+4*(t % 2)
        origin = (t+size//2)//step
        initial = (initial-slope*origin+width*bend*(origin % 8)**2) % (8*width)
        slope = (slope-2*width*bend*origin) % (8*width)
        gate = 1+((2*size-1)//3-low)//step
        odd += affine_count(width, slope+width, initial)
        # Independent checks of the reduction to one partial sum per prefix.
        endpoint = initial % (2*width)
        back = -pow(slope+width, -1, 2*width) % (2*width)
        triangle += floor_sum(endpoint, width, back, back)
        factor_count += endpoint
        if signature is not None:
            residues = (back*np.arange(1, endpoint+1)) % (2*width)
            original_sign ^= np.count_nonzero(residues >= width) % 2
            np.bitwise_xor.at(signature, residues % width, 1)
        stats["prefixes"] += 1
        for parity in (0, 1):
            base = initial+parity*(slope+width*bend)
            stride = 2*slope+4*width*(1-parity)

            def summed(mod, shift):
                stats["moment floors"] += 1
                return floor_sum(step, mod*width, stride, base+shift)

            def band(mod, start, end):
                return summed(mod, -start)-summed(mod, -end)

            second_bit = summed(2, width)
            fourth_bit = summed(4, width)
            third_bit = fourth_bit+summed(4, 2*width)
            total[0] += second_bit
            total[1] += third_bit
            total[2] += fourth_bit
            total[3] += band(8, 4*width, 5*width)+band(8, 6*width, 7*width)
            if t % 2:
                total[4] += second_bit+summed(2, 2*width-gate)
                total[5] += third_bit+summed(4, 4*width-gate)+summed(4, 3*width-gate)
    assert stats["moment floors"] == 17*stats["prefixes"]
    assert factor_count % 2 and triangle % 2 == total[0] % 2
    stats["triangles"] += 1
    if signature is not None:
        # The sign of each conjugate relative to the original product.
        assert original_sign == triangle % 2
        indices = 2*np.flatnonzero(signature)+1
        word = 0
        for j in range(width):
            multiple = pow(5, j, 4*width)
            sign = int((indices*multiple//(2*width)).sum()) % 2
            word |= sign << j
        assert word ^ rotate(word, width, width//2) == (1 << width)-1
        assert order(word, width) == width//2-1
        stats["signatures"] += width
    return tuple(v % 2 for v in total), odd % 4


def third_word(moments):
    a2, a3, a4, a5, b2, b3 = moments
    coefficients = (a5 ^ b3, a4 ^ b2, a3 ^ 1, a2, 1)
    return np.array([sum(c for j, c in enumerate(coefficients) if -u & j == j) % 2
                     for u in range(8)])


def direct(h, target, stats):
    size = 1 << h
    values = []
    for branch in (0, 1):
        t, roots = low_roots(size, branch, np.array([target]))
        high, low = np.divmod(roots[0]+size//2, size)
        values.append((high % 8, low-size//2))
    a, b = values
    gate = a[1] > (size-2)//6
    assert np.array_equal(b[0], (3-gate-a[0]) % 8)
    assert np.array_equal(b[1] % 2, 1-a[1] % 2)
    moments = [int(np.count_nonzero((a[0]+1) & j == j)) for j in range(2, 6)]
    for j in (2, 3):
        moments.append(sum(np.count_nonzero(((x+1) & j == j) & (v % 2 == e))
                           for e, (x, v) in enumerate(values)))
    word = third_word(moments)
    for x, y in ((2, 3), (-3, 5), (0, 0), (4, -2)):
        observed = np.zeros(8, dtype=np.int64)
        for e, tap in product((0, 1), repeat=2):
            degree = first(values[e][1]+size*(x+tap), e)+second(t+size*(y+tap))
            shifts = (degree-target)//size % 8
            observed ^= np.bincount(shifts, minlength=8) % 2
        assert np.array_equal(observed, np.roll(word, 3*y-x))
        stats["histogram bits"] += len(word)
    stats["direct lifts"] += 2*size
    return tuple(v % 2 for v in moments), int((a[0] % 2).sum() % 4)


def calibration_tests():
    stats = Counter()
    for h in range(5, 16, 2):
        size = 1 << h
        physical = (size//2-1)//3
        targets = range(1, size, 4) if h <= 9 else (physical, 1, 5, 13, 33, -7)
        a, b = centered_masks(size)
        anti = np.concatenate((b, 1-b))
        first_count = marginal(size, 6, -1, 0)
        assert first_count == a.sum() % 4
        step = 1 << ((h-1)//2)
        width = size//step
        for target in targets:
            moved = anti[(np.arange(size)-target) % (2*size)]
            other_count = marginal(size, -8, -3, target)
            assert other_count == moved.sum() % 4
            moments, count = calibrate(h, target, stats)
            assert (moments, count) == direct(h, target, stats)
            assert (first_count+other_count-count) % 4 == 2*(a @ moved % 2)
            assert moments[0] == (count+high_sum(h, 0, 0, target, 0, 0, 0, 2))//2 % 2
            slopes = set()
            for root, t in islice(rotation(target, 2*step), step):
                slope = -(16*t+3)*pow(12*root-1, -1, 2*width)
                slopes.add((slope+width) % (2*width))
            assert slopes == set(range(3, 2*width, 4))
            if target == physical and h <= 11:
                word = third_word(moments)
                for x in range(4):
                    count = sum(grouped_count(size, 8, target, e, x+j, j, stats)
                                for e, j in product((0, 1), repeat=2))
                    assert count % 2 == word[x]
                    stats["grouped comparisons"] += 1
            stats["panels"] += 1
        moved = anti[(np.arange(size)-physical) % (2*size)]
        kept = moved.reshape(-1, width).sum(axis=0)
        ones = (a*moved).reshape(-1, width).sum(axis=0)
        minimum = np.minimum(ones, kept-ones).sum()
        fold = (a[:size//2] ^ a[size//2:]) & moved[:size//2] & moved[size//2:]
        print("address corrections", h, int(minimum), "half pairs", int(fold.sum()))
    print("calibration", dict(stats))
    for h in range(5, 24, 2):
        stats = Counter()
        moments, count = calibrate(h, (2**(h-1)-1)//3, stats)
        word = "".join(map(str, third_word(moments)[:4]))
        print("prescribed", h, "prefixes", stats["prefixes"], "floors", stats["moment floors"],
              "odd mod 4", count, "moments", "".join(map(str, moments)), "word", word)


def norm(word, period, stripped):
    """After removing the forced zero, multiply by the reflection in the cyclic ring."""
    series = pascal(word, period) >> stripped
    assert series % 2
    polynomial = pascal(series, period)
    reciprocal = rotate(reverse_word(polynomial, period), period, 1)
    result = 0
    while polynomial:
        lowest = polynomial & -polynomial
        result ^= rotate(reciprocal, period, lowest.bit_length()-1)
        polynomial ^= lowest
    return pascal(result, period) % (1 << (period-stripped))


def affine_norm_tests():
    stats = Counter()
    for h in range(3, 9):
        width = 1 << h
        period = 2*width
        for w, start in product(range(h-1), (1, 3, -5, -7)):
            stride = 4 << w
            rows = []
            for j in range(width//stride+1):
                slope = start*pow(5, j << w, period) % period
                word = sum(1 << (y*slope % period) for y in range(width))
                converted = norm(word, period, width-1)
                moved = rotate(reverse_word(word, period), period, 7*j*j+9)
                assert norm(moved ^ ((1 << period)-1), period, width-1) == converted
                rows.append(converted)
                stats["norms"] += 1
            assert binary_rank(rows) == len(rows)
            for j in range(len(rows)):
                assert rows[0] & -rows[0] == 1 << (stride*j)
                rows = [a ^ b for a, b in zip(rows, rows[1:])]
            stats["panels"] += 1
    print("affine norms", dict(stats))


def window_matrix(size, step, period, target):
    """Bucket the whole modular graph once, then apply the two interval filters."""
    modulus = step*period
    coords = np.arange(modulus, dtype=np.int64)
    low = (coords+size//2)//step % period
    table = np.zeros((period, period), dtype=np.uint8)
    roots = np.empty(modulus, dtype=np.int64)
    for branch in (0, 1):
        roots[first(coords, branch) % modulus] = coords
        partners = roots[(target-second(coords)) % modulus]
        np.bitwise_xor.at(table, (low, low[partners]), 1)
    width = size//step
    for axis in (0, 1):
        distance = 1
        while distance < width:
            table ^= np.roll(table, -distance, axis=axis)
            distance *= 2
    return table ^ np.roll(table, (-width, -width), axis=(0, 1))


def direct_window(size, step, period, target, x, y):
    n = np.arange(-size//2, size//2, dtype=np.int64)
    count = 0
    for branch, shift in product((0, 1), repeat=2):
        v = n+step*x+shift*size
        t = n+step*y+shift*size
        degree = first(v[:, None], branch)+second(t)
        count += np.count_nonzero((degree-target) % (step*period) == 0)
    return count % 2


def forward_differences(rows):
    """The binary Pascal transform gives every difference at the first row."""
    differences = list(rows)
    bit = 1
    while bit < len(rows):
        for j in range(len(rows)):
            if j & bit:
                differences[j] ^= differences[j-bit]
        bit *= 2
    return differences


def rolling_orders(table, base, stats):
    period = len(table)
    dimension = period-base
    rows = [packed(row) for row in table]
    assert binary_rank(rows) == dimension
    assert binary_rank([rotate(row, period, 3) % (1 << dimension)
                        for row in rows[-dimension:]]) == dimension
    for start in (0, period//2+1):
        differences = forward_differences(rows[start:]+rows[:start])
        for j in range(dimension+1):
            expected = min(period, base+j)
            assert order(differences[j], period) == expected
            stats["orders"] += 1
    stats["ranks"] += 2


def shear_test(table, width, stats):
    period = len(table)
    base = 4*width-1
    precision = period-base
    units = []
    norms = []
    for y, row in enumerate(table):
        word = rotate(packed(row), period, -3*y)
        units.append(pascal(word, period) >> base)
        norms.append(norm(word, period, base))
    differences = forward_differences(units)
    products = forward_differences(norms)
    assert binary_rank(norms) >= period//4-2*width
    mask = (1 << (period//2+1))-1
    assert binary_rank([q & mask for q in norms]) >= period//8-width
    gamma = None
    for j in range(width+2, period//2-3*width):
        degree = 2*width+2*j
        assert differences[j] & -differences[j] == 1 << degree
        second = ((differences[j] >> (degree+1)) ^ (units[0] >> 1)) & 1
        if gamma is None:
            gamma = second
        assert second == gamma
        assert products[j] % (1 << (degree+2)) == 0
        assert products[j] >> (degree+2) & 1 == (width+j+gamma) % 2
        stats["sheared coefficients"] += 1
    stats["sheared panels"] += 1


def window_tests():
    stats = Counter()
    for h in range(3, 7):
        size = 1 << h
        for d, s in product(range(h+1), (3, 4, 5, 7, 9)):
            step = 1 << d
            width = size//step
            period = width << s
            if period > 512:
                continue
            for target in (1, 5, 13, -7):
                table = window_matrix(size, step, period, target)
                base = 4*width-1-int(d == 0)
                rolling_orders(table, base, stats)
                if d >= 2 and s >= 4 and period <= 128 and target == 1:
                    shear_test(table, width, stats)
                if h <= 4:
                    for x, y in ((0, 0), (-3, 5), (2, 3), (7, -1)):
                        check = direct_window(size, step, period, target, x, y)
                        assert table[y, x] == check
                        stats["literal cells"] += 1
                for a in range(1, period.bit_length()):
                    for b in range(1, period.bit_length()):
                        columns, rows = 1 << a, 1 << b
                        degree = period-base-1
                        if columns+rows-2 < degree:
                            continue
                        total = int(table[:rows, :columns].sum())
                        assert total % 2 == int(columns+rows-2 == degree)
                        stats["rectangles"] += 1
                        stats["boundary ones"] += int(columns+rows-2 == degree)
                distance = 4*width
                while distance < period//2:
                    table ^= np.roll(table, -distance, axis=1)
                    distance *= 2
                rolling_orders(table, base+period//2-4*width, stats)
                stats["panels"] += 1
                stats["beyond affine"] += s > h+1
    print("moving windows", dict(stats))


def physical_tests():
    length = 166_096_399
    for h in (110_730_997, 166_096_015):
        d = (h-1)//2
        interior = length-h-4
        assert h == 2*d+1 and d > 0
        assert d > 100 and (1 << 100) > 18_109_703*10**18
        assert 6*(2+d+2)**2 < (1 << 60)
        assert 2*length-64-h > interior+4
        print("physical", h, "prefix bits", d, "norm rank exponent", d//2,
              "interior period bits", interior, "unit-stride period bits", length-4)


if __name__ == "__main__":
    overlap_tests()
    affine_tests()
    calibration_tests()
    affine_norm_tests()
    window_tests()
    physical_tests()
