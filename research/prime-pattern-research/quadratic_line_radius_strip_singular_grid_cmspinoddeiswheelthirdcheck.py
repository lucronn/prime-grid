"""Test the normalized theta ladder and the third norm bit against raw sums."""

from collections import Counter
from functools import reduce
from math import isqrt

from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelchebcheck import LIMIT, MASK, dickson, multiply, power
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelregularbilinear import line, universal


def product(*terms):
    return reduce(multiply, terms, 1)


def shift(poly, amount):
    return 0 if amount > LIMIT else (poly << amount) & MASK


def solve(rhs, offset=0):
    """Zero-constant AS root, or the normalized root for positive offset."""
    assert offset > 0 or not rhs & 1
    root = 0
    while rhs:
        root ^= rhs
        rhs = shift(power(rhs, 2), offset)
    return root


def inverse(unit):
    assert unit & 1
    value = 1
    term = unit ^ 1
    while term:
        value = multiply(value, 1 ^ term)
        term = power(term, 2)
    assert multiply(value, unit) == 1
    return value


def squares(scale, period, residue, remove=0):
    bound = isqrt(LIMIT//scale + remove)
    total = 0
    for i in range(residue - ((bound+residue)//period)*period, bound+1, period):
        total ^= 1 << (scale*(i*i-remove))
    return total


def ladder(scale, stats):
    f0 = squares(scale, 4, 1, 1)
    a = f0
    j = solve(power(f0, 8), scale*8)
    aux = power(f0, 16)
    for r in range(2, 7):
        m = 1 << r
        h = 1 ^ shift(j, scale*(m*m-2*m))
        first = (multiply(a, h), multiply(a, j))
        inv_a, inv_b = map(inverse, first)
        inv_double = inverse(power(f0, m*m))

        def double(index, pair):
            left, right = pair
            offset = scale*m*(m-2*index)
            return (power(left ^ shift(right, offset), 4),
                    multiply(power(multiply(left, right), 2), inv_double))

        def between(index, pair, neighbor):
            left, right = pair
            v, w = neighbor
            offset = scale*2*m*(m-2*index-1)
            x = multiply(left, v) ^ shift(multiply(right, w), offset)
            y = multiply(left, w) ^ shift(multiply(right, v), scale*2*m)
            return multiply(power(x, 2), inv_a), multiply(power(y, 2), inv_b)

        for target in range(m+1):
            index, pair, neighbor = 0, (1, 0), first
            if target == m:
                index, pair = 1, first
                for _ in range(r):
                    pair = double(index, pair)
                    index *= 2
            else:
                for digit in bin(target)[2:]:
                    middle = between(index, pair, neighbor)
                    if digit == '1':
                        pair, neighbor = middle, double(index+1, neighbor)
                    else:
                        pair, neighbor = double(index, pair), middle
                    index = 2*index + int(digit)
            assert index == target
            for value, c in zip(pair, (target, m-target)):
                assert value == squares(scale, 2*m, c, c*c), (scale, m, c)
                stats["ladder bits"] += LIMIT+1
        a = first[0]
        j = solve(multiply(aux, power(j, 4)), scale*(4*m*m-4*m))
        aux = multiply(power(aux, 2), power(h, 8))


def cyclic(left, right, size):
    result = [0]*size
    for i, a in enumerate(left):
        for k, b in enumerate(right):
            result[(i+k) % size] ^= multiply(a, b)
    return result


def raised(vector, n):
    return [power(v, n) for v in vector]


def third(scale):
    f = squares(scale, 4, 1)
    p = solve(power(f, 8))
    h = 1 ^ p
    j = solve(product(power(p, 6), power(h, 2)))
    lo = [multiply(h, 1 ^ j), multiply(p, power(h, 2) ^ j),
          multiply(h, j), multiply(p, power(p, 2) ^ j)]
    extra = [
        lo[0], product(p, power(h, 10), 1 ^ j),
        product(h, j, power(p, 4) ^ power(j, 2)),
        product(power(p, 3), power(h, 8), 1 ^ j) ^ product(p, power(h, 6), j)
    ]
    scalar = product(power(p, 4), power(h, 12), power(j, 4))
    low = cyclic(lo, raised(lo, 2), 8)
    lift = cyclic(lo, raised(extra, 2), 8)
    cross = cyclic(extra, raised(lo, 2), 8)
    uncorrected = [low[i] ^ lift[i] ^ lift[i ^ 4] ^ cross[i] ^ cross[i ^ 4]
                   for i in range(8)]
    odd = [uncorrected[i] ^ multiply(scalar, low[i] ^ low[i ^ 4]) for i in range(8)]
    derived = [0]*16
    derived[0] = f
    wrong = [0]*16
    for level in range(4):
        size = 8 >> level
        exponent = 2 << (2*level)
        vector = odd if level == 0 else cyclic(lo, raised(lo, exponent), size)
        factor = power(f, 1+exponent)
        for c in range(1, 2*size, 2):
            i = ((c*c-1)//8) % size
            address = c << level
            derived[address] = multiply(factor, vector[i])
            wrong[address] = multiply(factor, uncorrected[i]) if level == 0 else derived[address]
    return derived, wrong


def direct(scale, stats):
    result = [0]*16
    for b in range(1, isqrt(LIMIT//scale)+1, 2):
        for a in range(isqrt((LIMIT//scale-b*b)//2)+1):
            energy = scale*(b*b+2*a*a)
            c = a*b % 32
            if not a or c not in (0, 16):
                result[min(c, -c % 32)] ^= 1 << energy
    # Compare the correct four-bit product law with ordinary cyclic addition.
    true, wrong = [0]*16, [0]*16
    for a in range(1, isqrt(LIMIT//(2*scale))+1, 2):
        for b in range(1, isqrt(LIMIT//scale-2*a*a)+1, 2):
            i, k = (a*a-1)//8, (b*b-1)//8
            bit = 1 << (scale*(b*b+2*a*a))
            assert (i+k+8*i*k) % 16 == ((a*a*b*b-1)//8) % 16
            true[(i+k+8*i*k) % 16] ^= bit
            wrong[(i+k) % 16] ^= bit
            stats["four-bit pairs"] += 1
    stats["untwisted errors"] += sum((x ^ y).bit_count() for x, y in zip(true, wrong))
    return result


def combine(first, second, cube):
    # Match the two oriented monomials in each nonzero Dickson pair.
    outputs = [0]*32
    for i, left in enumerate(first):
        for j, right in enumerate(second):
            if (i+j) % 2 == 0:
                continue
            value = multiply(left, right)
            for x in ({i, -i}):
                for y in ({j, -j}):
                    outputs[(x+cube*y) % 32] ^= value
    return outputs


def check():
    stats = Counter()
    factors = []
    seq = dickson(48, 16)
    for scale in (1, 3):
        ladder(scale, stats)
        derived, wrong = third(scale)
        expected = direct(scale, stats)
        assert derived == expected
        stats["factor bits"] += 16*(LIMIT+1)
        stats["omitted scalar"] += sum((x ^ y).bit_count() for x, y in zip(expected, wrong))
        factors.append(derived)
    correct = combine(*factors, 3)
    nocube = combine(*factors, 1)
    terms = universal(1022)
    for h in range(1, 512, 2):
        offsets = line(terms, h, stats, False)
        row = [0]*32
        poly = 0
        for address, count in offsets.items():
            row[address % 32] ^= count & 1
            if address > 0 and count & 1:
                poly ^= seq[address % 32]
        via_dickson = 0
        for c in range(1, 16, 2):
            bit = (correct[c] >> (2*h)) & 1
            assert bit == row[c] == row[-c]
            if bit:
                via_dickson ^= seq[c]
            stats["omitted cube"] += bit != (nocube[c] >> (2*h)) & 1
            stats["physical classes"] += 1
        assert via_dickson == poly
        stats["height polynomials"] += 1
    assert all(stats[key] for key in ("omitted scalar", "omitted cube", "untwisted errors"))
    print("Third norm bit", dict(stats))


if __name__ == "__main__":
    check()
