"""Two carries for the signed binary selector, tested on exact bilinear weights."""

from collections import Counter
from functools import lru_cache
from itertools import product
from math import comb, isqrt

from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelregular import rectangle
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelregularbilinear import universal, line
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelchebcheck import dickson


def lucas(m, target):
    if abs(target) > m or (m-target) % 2:
        return 0
    negative = (m-target)//2
    return int(negative & m == negative)


def signed_digits():
    counts = Counter()
    for k in range(1, 10):
        size = 1 << k
        expansion = Counter()
        for digits in product((-1, 0, 1), repeat=k):
            m = sum(abs(v) << i for i, v in enumerate(digits))
            target = sum(v << i for i, v in enumerate(digits))
            expansion[m, target] += 1
        assert max(expansion.values()) == 1
        for m in range(size):
            for target in range(-m, m+1, 2):
                assert expansion[m, target] == lucas(m, target)
                if k < 7:
                    assert lucas(m, target) == comb(m, (m-target)//2) % 2
                counts["lucas"] += 1
        for c in range(1, size, 2):
            switches = [i for i in range(0, k-1, 2) if (c >> i) & 3 == 1]
            for pick in range(1 << len(switches)):
                m = c+sum(2 << i for j, i in enumerate(switches) if (pick >> j) & 1)
                assert m < size and lucas(m, c)
                counts["switches"] += 1
    print("Signed digits", dict(counts))


def polynomial(terms, h, seq):
    # Independently pair positive and negative a in each unary-in-address factor.
    answer = 0
    for height in range(1, 2*h//3+1, 2):
        for (a, b), (f, g) in product(terms.get(2*h-3*height, ()), terms.get(height, ())):
            if a < 0 or f < 0:
                continue
            # D_j D_k = D_{j+k} + D_{|j-k|}. A zero factor index instead gives 1.
            if a*f:
                answer ^= seq[a*b+3*f*g] ^ seq[abs(a*b-3*f*g)]
            else:
                answer ^= seq[a*b+3*f*g]
    return answer


@lru_cache(None)
def address_masks(limit):
    return [sum(lucas(m, target) << m for m in range(limit))
            for target in range(limit)]


def compare(poly, row, targets, l, stats):
    assert len({x % (1 << l) for x in targets}) == 1
    lows = 1 << l
    r = targets[0] % lows
    assert 0 < r < lows
    high = [x//lows for x in targets]
    limit = max(max(targets)+1, poly.bit_length(), 2)
    masks = address_masks(1 << (limit-1).bit_length())
    direct = 0
    for x in targets:
        direct ^= masks[x]
    overlap = sum(masks[x].bit_count() for x in targets)-direct.bit_count()
    stats["overlap"] += overlap > 0
    accepted, first_only = 0, 0
    for m in range(0, limit, lows):
        upper = m//lows
        stay = sum(lucas(upper, j) for j in high) % 2
        carry = sum(lucas(upper, j+1) for j in high) % 2
        low_part = (1 << lows)-1
        if stay:
            first_only ^= (masks[r] & low_part) << m
        if carry:
            accepted ^= (masks[lows-r] & low_part) << m
    accepted ^= first_only
    assert (accepted ^ direct) & ((1 << limit)-1) == 0
    true = sum(row[x] for x in targets) % 2
    assert (accepted & poly).bit_count() % 2 == true
    stats["no carry"] += (first_only & poly).bit_count() % 2 != true
    early = poly & ((1 << (poly.bit_length()//2))-1)
    stats["short prefix"] += (accepted & early).bit_count() % 2 != true
    stats["subarrays"] += 1


def actual():
    stats = Counter()
    size = 192
    terms = universal(2*size)
    seq = dickson(2*size, 2*size)
    for h in range(1, size, 2):
        row = line(terms, h, stats, False)
        expected = 0
        for t, count in row.items():
            if t > 0 and count % 2:
                expected ^= seq[t]
        poly = polynomial(terms, h, seq)
        assert poly == expected and row[0] == 0
        stats["heights"] += 1
        for l in (2, 3, 4):
            for sign in (-1, 1):
                slots = [1+sign*(1 << l)*i for i in range(1, 5)]
                for lo in range(4):
                    for hi in range(lo+1, 5):
                        compare(poly, row, sorted(abs(x) for x in slots[lo:hi]), l, stats)
        if h % 8 not in (1, 7):
            continue
        left, right = rectangle(2*h//size, 1, 1)
        stride = (right-left)*size//8
        level = (stride & -stride).bit_length()-1
        for edge in (left, -right):
            first = edge*size//4
            for t in range(first+1, first+stride, 4):
                norm = h*h-2*t*t
                if norm % 32 != 15 or norm % 3 != 1:
                    continue
                values = sorted((abs(t), abs(t+stride)))
                for selected in (values, values[:1], values[1:]):
                    compare(poly, row, selected, level, stats)
                    stats["actual nodes"] += 1
    print("Projection", dict(stats))


if __name__ == "__main__":
    signed_digits()
    actual()
