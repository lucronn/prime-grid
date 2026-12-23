"""Binary Jacobi dissection, low-digit rank and paired section telescoping."""

from collections import Counter
from math import isqrt
from random import Random

from primitive import multiply


def polynomial(indices, width):
    value = 0
    for n in indices:
        if 0 <= n < width:
            value ^= 1 << n
    return value


def dilate(poly, step, width):
    return polynomial((step*i for i in range((width+step-1)//step) if poly >> i & 1), width)


def section(poly, step, offset=0):
    return sum(((poly >> i) & 1) << ((i-offset)//step)
               for i in range(offset, poly.bit_length(), step))


def divide_series(numerator, denominator, width):
    assert denominator & 1
    result = 0
    mask = (1 << width)-1
    remainder = numerator & mask
    while remainder:
        term = remainder & -remainder
        result |= term
        remainder ^= (denominator << (term.bit_length()-1)) & mask
    return result


def theta(step, width):
    bound = isqrt(width)+1
    return polynomial((2*step*k*k+k for k in range(-bound, bound+1)), width)


def jacobi_checks(width, stats):
    size = 8*width
    bound = isqrt(size)+1
    odd_bits = 2*((1 << size)-1)//3
    sections = []
    for slope in (5, 1):
        unary = polynomial((6*k*k-slope*k for k in range(-bound, bound+1)), size)
        derivative = divide_series(unary & odd_bits, unary, size)
        lambert = 0
        for a in range(1, size, 2):
            if a % 12 in (6-slope, 6+slope):
                for j in range(a, size, a):
                    lambert ^= 1 << j
        assert derivative == lambert
        stats["Lambert"] += size
        sections.append((unary, section(derivative, 2, 1)))
    (q, left), (s, right) = sections
    cap = size//2
    mask = (1 << cap)-1
    tri = theta(1, cap)
    tri3 = dilate(tri, 3, cap)
    tri12 = dilate(tri, 12, cap)
    assert divide_series(multiply(s, tri12), q, cap) == left
    assert divide_series(multiply(q, tri12) << 2, s, cap) == right
    assert multiply(left, right) & mask == (dilate(tri, 24, cap) << 2) & mask
    assert left ^ right == (dilate(tri, 4, cap) ^ (tri12 << 1)) & mask
    assert left ^ right == multiply(tri, tri3) & mask
    stats["lost shift"] += (right ^ (right >> 2)).bit_count()
    return section(left, 4), section(right, 4)


def variable_terms(width):
    mask = (1 << width)-1
    tri = theta(1, width)
    ratio = divide_series(dilate(tri, 3, width), tri, width)
    factor = dilate(ratio, 4, width)
    variable = (factor << 1) & mask
    powers = [1]
    for i in range(1, width):
        powers.append(multiply(powers[-1], variable) & mask)
        assert powers[-1] & -powers[-1] == 1 << i
    return factor, powers


def transport(value, powers):
    """Triangular solution for the coefficients in X(q)."""
    result = 0
    while value:
        term = value & -value
        result |= term
        value ^= powers[term.bit_length()-1]
    return result


def evaluate(poly, powers):
    result = 0
    while poly:
        term = poly & -poly
        result ^= powers[term.bit_length()-1]
        poly ^= term
    return result


def blocks(poly, step):
    mask = (1 << step)-1
    return sum((((poly >> j) & mask).bit_count() % 2) << (j//step)
               for j in range(0, poly.bit_length(), step))


def transfer_checks(width, left, stats):
    mask = (1 << width)-1
    tri = theta(1, width)
    factor, powers = variable_terms(width)
    variable = powers[1]
    v = transport(tri, powers)
    p = transport(factor, powers)
    g = 1 | polynomial((j for j in range(1, width)
                        if (j & -j).bit_length() % 2 == 0), width)
    assert g ^ dilate(g, 4, width) == divide_series(4, 17, width)
    squares = polynomial((c*n*n for c in (1, 3) for n in range(1, isqrt(width)+1)), width)
    square2 = dilate(squares, 2, width)
    r = divide_series(variable, 1 ^ variable, width)
    assert r == squares ^ square2
    assert evaluate(g, powers) == 1 ^ square2
    assert multiply(tri, 1 ^ square2) & mask == left
    for depth in (2, 4, 6, 8):
        step = 1 << depth
        length = width//step
        keep = (1 << length)-1
        zero = section(v, step)
        lane = 0
        masked = 0
        collapsed = 0
        for level in range(1, depth+1):
            low = 1 << level
            unary = theta(low, width)
            assert section(v, low) == transport(unary, powers) & ((1 << (width//low))-1)
            chunk = blocks(section(v, low), step//low)
            lane ^= chunk
            stats["missing layer"] += chunk.bit_count()
            collapsed ^= section(multiply(unary, r) & mask, step//low) & keep
        for i in range(1, step):
            if g >> i & 1:
                masked ^= section(v, step, i)
        assert masked == lane
        expected = section(transport(left, powers), step)
        crossed = divide_series(lane << 1, 3, length)
        assert expected == (multiply(zero, g) ^ crossed) & keep
        assert evaluate(crossed, powers) & keep == collapsed
        stats["missing block edge"] += (collapsed ^ divide_series(collapsed, 1 ^ variable,
                                                                      length)).bit_count()
        boundary = section(multiply(theta(2, width), squares) & mask, step//2)
        terminal = multiply(theta(step, width), square2)
        assert collapsed == (boundary ^ terminal) & keep
        assert section(left, step) == (theta(step, width) ^ boundary) & keep
        stats["lost terminal"] += (terminal & keep).bit_count()
        stats["layer bits"] += length
    return v, p, g


def rank_checks(width, left, v, p, g, stats):
    mask = (1 << width)-1
    rng = Random(274)
    for depth in range(2, 9):
        step = 1 << depth
        for trial in range(8):
            targets = {step*rng.randrange(1, width//step) for _ in range(5)}
            transposed = 0
            expected = 0
            skipped = 0
            for h in targets:
                multiplier = g
                for j in range(depth, width.bit_length()):
                    if h >> j & 1:
                        multiplier = multiply(multiplier, dilate(p, 1 << j, width)) & mask
                transposed ^= polynomial((h-i for i in range(h+1) if multiplier >> i & 1),
                                          width)
                expected ^= left >> h & 1
                skipped ^= multiply(v, g) >> h & 1
            assert (transposed & v).bit_count() % 2 == expected
            stats["lost transport"] += skipped != expected
            low_mask = ((1 << step)-1) ^ 1
            low = g & low_mask
            rows = [transposed >> i & (low_mask | 1) for i in range(0, width, step)]
            assert all((row & low_mask) in (0, low) for row in rows)
            top = max(targets)//step
            assert rows[top] == 1 and rows[top-1] & low_mask == low != 0
            if depth % 2 == 0:
                assert low.bit_count() == (step-1)//3
            stats["rank two"] += 1


def physical_checks(width, left, right, stats):
    counts = Counter()
    for x in range(-isqrt(width), isqrt(width)+1):
        for v in range(-isqrt(width), isqrt(width)+1):
            level = 2*x*x+x+9*v*v-2*v
            if 9*level+2 < width:
                counts[level] += 1
    companion = polynomial((3*j*j for j in range(1, isqrt(width)+1)), width)
    leakage = multiply(theta(1, width), dilate(companion, 2, width)) & ((1 << width)-1)
    stats["outside class"] += leakage.bit_count()
    for h in range(2, width, 9):
        level = (h-2)//9
        n = 8*h+1
        pairs = sum(n % d == 0 for d in range(1, isqrt(n)+1))
        assert (left >> h & 1) == (right >> h & 1) == counts[level] % 2 == pairs % 2
        assert not (leakage >> h & 1)
        stats["prime" if pairs == 1 else "composite"] += 1
        stats["multiple"] += counts[level] > 1
    for base in (2, 6, 10, 14):
        for bit in range(5):
            word = 0
            expected = 0
            for i in range(4):
                for d in range(4):
                    t = base+4*i+16*d
                    if (1+2*(i+4*d)) >> bit & 1:
                        word ^= 1 << (9*t+2)
                        expected ^= counts[t] & 1
            assert (word & left).bit_count() % 2 == expected
            assert (word & right).bit_count() % 2 == expected
            stats["weighted"] += 1
    rng = Random(27417)
    for _ in range(48):
        levels = [2+4*rng.randrange(24) for _ in range(9)]
        levels.extend((levels[0], levels[1]))
        selected = Counter(levels)
        mask = polynomial((9*t+2 for t in levels), width)
        expected = sum(counts[t] for t in levels) % 2
        assert mask.bit_count() == sum(n % 2 for n in selected.values())
        assert (mask & left).bit_count() % 2 == expected
        assert (mask & right).bit_count() % 2 == expected
        stats["deduplicated by union"] += sum(counts[t] for t in selected) % 2 != expected
        stats["mixed masks"] += 1


if __name__ == "__main__":
    stats = Counter()
    width = 1024
    left, right = jacobi_checks(width, stats)
    v, p, g = transfer_checks(width, left, stats)
    rank_checks(width, left, v, p, g, stats)
    physical_checks(width, left, right, stats)
    print(dict(stats))
    assert all(stats[k] for k in ("lost shift", "lost transport", "missing block edge",
                                   "lost terminal", "missing layer", "outside class",
                                   "prime", "composite", "multiple", "deduplicated by union"))
