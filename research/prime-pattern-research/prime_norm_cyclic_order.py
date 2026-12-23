"""Exact interval orders, high-multiplicity obstructions and physical impulse tests."""

from collections import Counter
from fractions import Fraction as F
from functools import cache, reduce
from itertools import product
from math import comb
from operator import xor

from prime_norm_circle_sections import ORDER, POLY, WIDTH
from prime_norm_cyclic_guards import H, K, unary
from prime_norm_half_lottery_fold import reciprocal, taps
from primitive import multiply, rotate


def low(value):
    return value & -value


@cache
def pascal_masks(size):
    masks = []
    for i in range(size.bit_length()-1):
        step = 1 << i
        masks.append(((1 << size)-1)//((1 << step)+1))
    return masks


def pascal(bits, size):
    for j, mask in enumerate(pascal_masks(size)):
        bits ^= (bits >> (1 << j)) & mask
    return bits


def order(bits, size):
    transformed = pascal(bits, size)
    return low(transformed).bit_length()-1 if transformed else size


def support(exponents, size):
    return reduce(xor, (1 << (int(i) % size) for i in exponents), 0)


def interval_order(a, b, start, length):
    center = a*(2*start+length-1)+b
    if not center:
        return float("inf")
    return (low(length)+low(center))//2-1


def intervals():
    stats = Counter()
    for a, b, start in product((1, 3, 5), (-3, -1, 1, 3), range(-32, 33)):
        bits = 0
        for length in range(1, 49):
            j = start+length-1
            bits ^= 1 << ((j*(a*j+b)//2) % 1024)
            expected = interval_order(a, b, start, length)
            value = order(bits, 1024)
            assert value == min(1024, expected)
            stats["intervals"] += 1
            stats["zero"] += not bits
            stats["wrong length only"] += value != low(length)-1
    assert stats["zero"] and stats["wrong length only"]
    print("intervals", dict(stats))


def fold(bits, size):
    limit = 1 << (bits.bit_length()-1).bit_length()
    while limit > size:
        limit //= 2
        bits = (bits ^ (bits >> limit)) & ((1 << limit)-1)
    return bits


def clips(k):
    side = 1 << k
    top = 511*side**2//(512*96)
    u, v = unary(4*top+1)
    raw = list(map(int, u)), list(map(int, v))
    normalized = [i//4 for i in raw[0]], [i//4 for i in raw[1] if i % 4 == 1]
    length = side//4
    left = (2-2*length)//3
    padded = ([j*(3*j-1)//2 for j in range(left, left+length)],
              [j*(8*j+3) for j in range(-side//16, side//16)])
    assert all(set(source) <= set(target) for source, target in zip(normalized, padded))
    for name, (xs, ys) in (("raw", raw), ("normalized", normalized), ("padded", padded)):
        first = 0 if len(xs) % 2 else low(len(xs))//2
        if name == "padded":
            first = length-1
        elif name == "raw":
            first *= 4
        yield name, xs, ys, first+low(len(ys))-1


def product_orders(mask):
    stats = Counter()
    for k, size in product((6, 8, 10), (64, 256, 1024)):
        selector = taps(fold(mask, size))
        for name, xs, ys, unary_order in clips(k):
            for stride, unit in product((1, 2, 12, 24, 64, 512), (1, 3, 11)):
                u = support((unit*x+17 for x in xs), size)
                v = support((unit*y for y in ys), size)
                weights = support((unit*stride*i for i in selector), size)
                combined = fold(multiply(multiply(u, v), weights), size)
                assert order(combined, size) == min(size, unary_order+low(stride))
                stats[name] += 1
                stats["zero"] += not combined
    print("products", dict(stats))


def sparse_bounds():
    stats = Counter()
    for size in (2, 4, 8, 16):
        for bits in range(1, 1 << size):
            value = order(bits, size)
            copies = 1 << (bits.bit_count().bit_length()-1)
            assert value <= size-size//copies
            stats["words"] += 1
            stats["equality"] += value == size-size//copies
            for stride in (1, 2, 3):
                length = (size-value+low(stride)-1)//low(stride)
                diff = bits
                for bit in range(length.bit_length()):
                    if length >> bit & 1:
                        diff ^= rotate(diff, stride << bit, size)
                assert not diff
                stats["differences"] += 1
    # Two different first factors, both injective on low keys, two translates each.
    size, period = 128, 8
    for i, j in product(range(16), repeat=2):
        a = support((x+period*((i*x+1) % 16) for x in range(period)), size)
        b = support((x+period*((j*x+3) % 16) for x in range(period)), size)
        grouped = a ^ rotate(a, i+1, size) ^ b ^ rotate(b, j+3, size)
        shared = 1 | (1 << 5)
        result = fold(multiply(shared, grouped), size)
        assert not result or order(result, size) <= size-size//4+period-1+order(shared, size)
        stats["shared"] += 1
    assert stats["equality"]
    print("sparse masks", dict(stats))


def holes():
    # With h=1 guarded at five and h=0 at eleven, every term of every mask vanishes.
    size, stride, top = 16_384, 1100, 3300
    assert 2*top+4*stride < size
    u, v = unary(top)
    occupied = {int(x+y+i*stride) % size for x in u for y in v for i in range(5)}
    roots = [r for r in range(25*121) if (24*(r+size)+7) % 25 == 5
             and all((24*(r-i*stride)+7) % 121 in range(11, 121, 11) for i in range(5))]
    assert roots
    empty = [roots[0]+j*25*121 for j in range(4)]
    assert max(empty) < size and len({x % 4 for x in empty}) == 4
    assert occupied.isdisjoint(empty)
    assert len({x % 4 for x in occupied}) == 4
    print("CRT holes", empty, "occupied", len(occupied))
    assert H-40-13_154_338-50 > 67
    assert H-25-22 > K+4


def differences(mask):
    limit = (1 << WIDTH)-1
    def equation(power):
        return reduce(xor, (mask << j for j in range(power+1) if j & power == j)) & limit

    row = equation(41)
    second = (row << 1) & limit
    assert equation(42) == row ^ second
    common = (row & second).bit_count()
    counts = [WIDTH-(row | second).bit_count(), row.bit_count()-common,
              second.bit_count()-common, common]
    pairs = sum(comb(count, 2) for count in counts)
    whole = ORDER
    singles_bound = (whole+3*92701)//4
    pair_bound = (comb(whole, 2)+3*(92705**2-whole)//2)//4
    assert counts[0] <= singles_bound and pairs <= pair_bound
    L = 2**21
    u, v, cap = F(".2811038975")/L, F(".2811039304")/L, F(".0790194197")/L**2
    debit = WIDTH*F(".0000000084")/L
    for singles, double in ((counts[0], pairs), (singles_bound, pair_bound)):
        union = 2*(singles*v+double*cap+comb(WIDTH, 2)*cap/3+debit)
        assert union < F(".485")
        print("41 differences", counts, singles, double, "two-row upper", float(union))
    size = equation(42).bit_count()
    failure = size*u-size*(size-1)*cap-debit
    assert failure > F(".19")
    print("42 differences, active slots, per-reply error lower", size, float(failure))


if __name__ == "__main__":
    coefficients, _ = reciprocal(POLY, ORDER)
    intervals()
    product_orders(coefficients)
    sparse_bounds()
    holes()
    differences(coefficients)
