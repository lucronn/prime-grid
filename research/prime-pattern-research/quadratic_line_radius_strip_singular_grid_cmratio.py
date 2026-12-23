"""Laurent coefficients of a restricted bilateral theta quotient, over F2."""

from collections import Counter
from math import isqrt

from quadratic_line_radius_strip_singular_grid_cmdual import (
    change_of_coordinate, rank,
)
from quadratic_line_radius_strip_singular_grid_cmdyadic import multiply, positions, ratios
from quadratic_line_radius_strip_singular_grid_cmsection import product


def triangular_division(width, address, bound):
    """Coefficient at Z^m is a packed Laurent polynomial with exponent origin bound."""
    rows = [0]*(bound+1)
    for j in range(-isqrt(bound), isqrt(bound)+1):
        if j % width == address:
            rows[j*j] ^= 1 << (bound+j)
    for m in range(1, bound+1):
        for j in range(1, isqrt(m)+1):
            previous = rows[m-j*j]
            rows[m] ^= (previous << j) ^ (previous >> j)
        assert rows[m].bit_length() <= bound+m+1
        assert rows[m] & ((1 << (bound-m))-1) == 0
    return rows


def extracted(rows, d):
    bound = len(rows)-1
    assert abs(d) <= bound
    for m in range(abs(d)+1, bound+1, 2):
        assert rows[m] >> (bound+d) & 1 == 0
    return sum(((rows[m] >> (bound+d)) & 1) << ((m-abs(d))//2)
               for m in range(abs(d), bound+1, 2))


def small_masks(width, length):
    result = [0]*width
    for j in range(isqrt(2*length)+1):
        index = j*(j+1)//2
        if index < length:
            result[j % width] ^= 1 << index
            result[(-1-j) % width] ^= 1 << index
    return [product(r, 2*length, length-1) for r in result]


def predicted(masks, address, d, length, clear=False):
    width = len(masks)
    if d < 0:
        return predicted(masks, -address % width, -d, length, clear)
    result = 0
    if not d:
        for i in range(min(address, width-address), width//2):
            result ^= masks[i]
    else:
        terms = width if clear else (length+d-1)//d
        for i in range(terms):
            result ^= masks[(i-address) % width] << (i*d)
    return result & ((1 << length)-1)


def binary_rank(moments, length, size):
    """Expand p-adic multiplication blocks in the basis 1,...,p^(length-1)."""
    mask = (1 << length)-1
    rows = []
    for i in range(size):
        for shift in range(length):
            rows.append(sum(((moments[i+j] << shift) & mask) << (j*length)
                            for j in range(size)))
    return rank(rows)


def check_ranks(rows, width, address, stats):
    size = 5
    for b in range(width//2, 3*width//2):
        offsets = [b+width*j for j in range(2*size-1)]
        raw = [extracted(rows, d) & ((1 << 32)-1) for d in offsets]
        cleared = [word ^ (word << (width*d)) for word, d in zip(raw, offsets)]
        orders = []
        for j in range(size):
            r = (j-address) % width
            a = min(r, width-1-r)
            orders.append(a*(a+1)//2+b*j+width*j*(j-1))
        for length in (8, 16, 32):
            for count, values in ((size, raw), (min(size, width), cleared)):
                expected = sum(max(0, length-v) for v in orders[:count])
                assert binary_rank(values, length, size) == expected
                stats["binary ranks"] += 1
            stats["longer raw"] += len(orders) > width and orders[width] < length


def check_laurent(width, stats):
    bound = 144 if width <= 8 else 64
    masks = small_masks(width, 33)
    for address in range(width):
        rows = triangular_division(width, address, bound)
        for d in range(-64, 65):
            length = 1+(64-abs(d))//2
            mask = (1 << length)-1
            actual = extracted(rows, d) & mask
            expected = predicted(masks, address, d, length)
            assert expected == actual
            if width == 2:
                simple = int(address == 0) if not d else sum(1 << i for i in range(0, length, abs(d)))
                assert simple == actual
            if d:
                cleared = predicted(masks, address, d, length, clear=True)
                assert cleared == (actual ^ (actual << (width*abs(d)))) & mask
                stats["omitted denominator"] += cleared != actual
                stats["wrong sign"] += actual != predicted(masks, address, -d, length)
            stats["offset bits"] += length
            stats["coefficients"] += 1
        if width <= 8:
            check_ranks(rows, width, address, stats)


def change(word, coords):
    powers, images, _ = coords
    result = 0
    while word:
        i = (word & -word).bit_length()-1
        word ^= powers[i]
        result ^= images[i]
    return result


def check_specialization(s, coords, stats):
    q = 1 << s
    length = len(coords[0])
    mask = (1 << length)-1
    bound = q*length-1
    coarse = ratios(s, bound)[1]
    for h in (1, 2, 3):
        width = 1 << h
        fine = ratios(s+h, bound)
        last = (length-1)//(2*q-1)
        masks = small_masks(width, last+1)
        direct = [0]*width
        full = 0
        for z in range(-last, last+1):
            exponent = z+2*q*z*z
            if exponent < length:
                direct[z % width] ^= 1 << exponent
                full ^= 1 << exponent
        denominator = change(full, coords)
        for address in range(width):
            word = 0
            for d in range(-last, last+1):
                for j in positions(predicted(masks, address, d, 1+last//2)):
                    index = d+2*q*(abs(d)+2*j)
                    if index < length:
                        word ^= 1 << index
            lifted = 0
            for index in positions(word):
                lifted ^= coarse << (q*index)
            assert lifted & ((1 << (bound+1))-1) == fine[1+4*q*address]
            assert multiply(change(word, coords), denominator, mask) == change(direct[address], coords)
            stats["masks"] += 1
            stats["nonempty"] += bool(word)


def check_orbits(s, h):
    q = 1 << s
    width = 1 << (h-s)
    length = 1024
    mask = (1 << length)-1
    words = []
    for g in range(1-2*q, 2*q, 4):
        partial = [0]*width
        last = 1+isqrt(length//(2*q))
        for z in range(-last, last+1):
            exponent = g*z+2*q*z*z
            if exponent < length:
                partial[z % width] ^= 1 << exponent
        coarse = 0
        for piece in partial:
            coarse ^= piece
        assert coarse & 1
        inverse = 1
        factor = coarse
        while factor != 1:
            inverse = multiply(factor, inverse, mask)
            factor = sum(1 << (2*i) for i in positions(factor) if 2*i < length)
        assert multiply(inverse, coarse, mask) == 1
        trace = 0
        for piece in partial:
            word = multiply(inverse, piece, mask)
            trace ^= word
            words.append(word)
        assert trace == 1
    assert len(words) == 1 << h
    assert rank(words) == (1 << h)-q+1
    return len(words)


if __name__ == "__main__":
    for widths in ((2, 4, 8), (16, 32)):
        results = Counter()
        for width in widths:
            check_laurent(width, results)
        print("Widths", widths, dict(results))
    coords = change_of_coordinate(128)
    for depths in ((1, 2, 3), (4, 5)):
        results = Counter()
        for s in depths:
            check_specialization(s, coords, results)
        print("Depths", depths, dict(results))
    orbits = [check_orbits(s, h) for h in range(2, 6) for s in range(1, h)]
    print("Ranks, conjugates", len(orbits), sum(orbits))
