"""Mixed-scale identities, normal-basis ranks and cyclic spans of clipped masks."""

from collections import Counter
from functools import lru_cache, reduce
from math import isqrt
from operator import xor

from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelregularbilinear import universal, line
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelchebcheck import dickson
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheeldicksoncarry import compare
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelthirdcheck import squares as short_squares


MAX_ENERGY = 2047
MASK = (1 << (MAX_ENERGY+1))-1
LONG = 16383
HEIGHTS = sum(1 << (2*h) for h in range(1, 1024, 2) if h % 8 in (1, 7))


def multiply(left, right, mask=MASK):
    if left.bit_count() < right.bit_count():
        left, right = right, left
    result = 0
    while right:
        bit = right & -right
        result ^= left << (bit.bit_length()-1)
        right -= bit
    return result & mask


def frobenius(series, factor):
    if factor > MAX_ENERGY:
        return series & 1
    result = 0
    while series:
        bit = series & -series
        exponent = factor*(bit.bit_length()-1)
        if exponent > MAX_ENERGY:
            break
        result |= 1 << exponent
        series -= bit
    return result


def units(m):
    return range(1, m//2, 2)


@lru_cache(None)
def section(scale, m, c):
    result = 0
    for n in range(-isqrt(LONG//scale), isqrt(LONG//scale)+1):
        if (n-c) % m == 0:
            result ^= 1 << (scale*n*n)
    return result


def rotation(stats):
    mask = (1 << (LONG+1))-1
    for m in (4, 8, 16, 32, 64, 128):
        for scale in (1, 3):
            auxiliary = section(3*scale*m*m//4, 4, 1)
            for c in units(m):
                a = section(scale, m, c)
                b = section(3*scale, m, c)
                term = section(4*scale, m//2, (c+m//4) % (m//2))
                fourth = section(4*scale, m, c)
                cross = multiply(term, auxiliary, mask)
                assert multiply(a, b, mask) == fourth ^ cross
                stats["rotation bits"] += LONG+1
                stats["missing second term"] += cross.bit_count()


def unit_product(left, right, m):
    result = [0]*(m//2)
    for i in units(m):
        for j in units(m):
            k = i*j % m
            result[min(k, m-k)] ^= multiply(left[i], right[j])
    return result


def telescoping(stats):
    for m in (4, 8, 16, 32):
        unary = [short_squares(1, m, c) & MASK for c in range(m//2)]
        odd = unit_product(unary, [frobenius(x, 2) for x in unary], m)
        for j in (1, 2, 3):
            direct = [0]*(m//2)
            scale = 2 << (2*j)
            for b in range(1, isqrt(MAX_ENERGY)+1, 2):
                for a in range(1, isqrt((MAX_ENERGY-b*b)//scale)+1, 2):
                    c = a*b % m
                    direct[min(c, m-c)] ^= 1 << (b*b+scale*a*a)
            left, right = direct, odd
            for i in range(1, 2*j+1):
                shifted = [frobenius(x, 1 << i) for x in odd]
                if i % 2:
                    left = unit_product(left, shifted, m)
                else:
                    right = unit_product(right, shifted, m)
            assert left == right and any(left)
            stats["cleared even bits"] += m//4*(MAX_ENERGY+1)


def factor(m, scale, stats):
    values = [0]*m
    raw = [0]*m
    for b in units(m):
        left = section(scale, m, b) & MASK
        for a in range(m):
            right = section(2*scale, m, a) & MASK
            values[a*b % m] ^= multiply(left, right)
    for b in range(1, isqrt(MAX_ENERGY//scale)+1, 2):
        radius = isqrt((MAX_ENERGY//scale-b*b)//2)
        for a in range(-radius, radius+1):
            raw[a*b % m] ^= 1 << (scale*(b*b+2*a*a))
    assert values == raw
    stats["signed factor bits"] += m*(MAX_ENERGY+1)
    return values


def mixed(m, first, third, ninth, stats):
    correct, nocube, origin = [[0]*m for _ in range(3)]
    for i in range(m):
        for j in range(1-i % 2, m, 2):
            value = multiply(first[i], third[j]) & HEIGHTS
            removed = multiply(third[i], ninth[j]) & HEIGHTS
            correct[(i+3*j) % m] ^= value
            origin[3*(i+3*j) % m] ^= removed
            nocube[(i+j) % m] ^= value
    stats["missing cube"] += sum((a ^ b).bit_count() for a, b in zip(correct, nocube))
    stats["kept origin"] += sum(v.bit_count() for v in origin)
    return [a ^ b for a, b in zip(correct, origin)]


def physical(stats):
    terms = universal(MAX_ENERGY)
    rows = []
    seq = dickson(256, 256)
    for h in range(1, 1024, 2):
        if h % 8 not in (1, 7):
            continue
        counts = line(terms, h, stats, False)
        odd = [t for t, n in counts.items() if n % 2 and (h*h-2*t*t) % 3 == 1]
        rows.append((h, odd))
        if h < 192:
            poly = reduce(xor, (seq[t] for t in odd if t > 0), 0)
            for c in range(1, 16, 2):
                for lo in range(3):
                    for hi in range(lo+1, 4):
                        norm = h*h-2*c*c
                        if norm % 3 == 1 and norm % 32 == 15:
                            targets = [c+48*k for k in range(lo, hi)]
                            compare(poly, counts, targets, 4, stats)
    return rows


def collect(rows, m, d):
    result = [0]*m
    for h, odd in rows:
        for t in odd:
            if d == 8 or (h*h-2*t*t) % (2*d) == d-1:
                result[t % m] ^= 1 << (2*h)
    return result


def rank(vectors):
    basis = {}
    for value in vectors:
        while value:
            pivot = value.bit_length()
            if pivot not in basis:
                basis[pivot] = value
                break
            value ^= basis[pivot]
    return len(basis)


def mask_spans(data, m, d, stats):
    # d=8 denotes the two orbits before the full dyadic graph.
    step = pow(25, d//8, m)
    length = m//d
    ranks = []
    for c in units(d):
        multipliers = [pow(step, i, m) for i in range(length)]
        base = [data[c*u % m] for u in multipliers]
        dimension = rank(base)
        ranks.append(dimension)
        if d == 8:
            assert dimension == length
        for v in range(max((m.bit_length())//2, d.bit_length()-1), m.bit_length()-1):
            stride = 3 << v
            order = m >> v
            for count in range(1, min(7, order)+1):
                start = c - 3*stride
                translated = [reduce(xor, (data[(start+j*stride)*u % m]
                                            for j in range(count)), 0)
                              for u in multipliers]
                loss = ((count & -count)-1)*(1 << v)//d
                assert rank(translated) == max(0, dimension-loss)
                stats["mask spans"] += 1
                stats["even lengths"] += int(count % 2 == 0)
                stats["zero spans"] += int(not any(translated))
    return ranks


def check():
    stats = Counter()
    rotation(stats)
    telescoping(stats)
    rows = physical(stats)
    previous = None
    for m in (8, 16, 32, 64, 128, 256):
        reference = collect(rows, m, 8)
        if m <= 128:
            values = mixed(m, *(factor(m, scale, stats) for scale in (1, 3, 9)), stats)
            assert reference == values
            stats["mixed signed bits"] += m*(MAX_ENERGY+1)
        if previous is not None:
            for i in range(m//2):
                assert reference[i] ^ reference[i+m//2] == previous[i]
                stats["trace classes"] += 1
        assert rank(reference) == m//4
        previous = reference
        all_ranks = {d: mask_spans(collect(rows, m, d), m, d, stats)
                     for d in (8, 16, 32) if d <= m}
        print("period", m, "rank", rank(reference), "orbit ranks", all_ranks)
    assert all(stats[key] for key in ("missing cube", "kept origin", "no carry", "short prefix"))
    print("Mixed product", dict(stats))


if __name__ == "__main__":
    check()
