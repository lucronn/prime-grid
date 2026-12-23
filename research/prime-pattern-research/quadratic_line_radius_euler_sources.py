"""All-ones sections, valuation sources and the Gaussian first source."""

from collections import Counter
from itertools import product
from math import gcd, isqrt

import numpy as np


def indices(bits):
    while bits:
        bit = bits & -bits
        yield bit.bit_length()-1
        bits ^= bit


def mult(a, b, limit):
    if a.bit_count() < b.bit_count():
        a, b = b, a
    result = 0
    for i in indices(b):
        result ^= a << i
    return result & ((1 << (limit+1))-1)


def section(bits, modulus, residue=0):
    return sum(1 << (j//modulus) for j in indices(bits) if j % modulus == residue)


def pentagonal_power(exponent, limit):
    result = 1
    for i in indices(exponent):
        term = 0
        width = isqrt(limit >> i)
        for m in range(-width, width+1):
            j = m*(3*m-1)//2 << i
            if j <= limit:
                term ^= 1 << j
        result = mult(result, term, limit)
    return result


def triangular(limit, stride=1):
    return sum(1 << (stride*i*(i+1)//2) for i in range(isqrt(2*limit//stride)+1)
               if stride*i*(i+1)//2 <= limit)


def bilateral(limit, a, b, c=0):
    size = isqrt(limit)+1
    result = 0
    for i in range(-size, size+1):
        j = a*i*i+b*i+c
        if 0 <= j <= limit:
            result ^= 1 << j
    return result


def lambert(limit):
    return sum(1 << (d*i*i) for d in (1, 2) for i in range(1, isqrt(limit//d)+1))


def prefix_checks(a, counts, stats):
    x = 2**a
    limit = x*x//8
    depth = a-3
    angular = pentagonal_power(27, limit-1) << 1
    gaussian = pentagonal_power(51, limit-2) << 2
    assert angular == mult(triangular(limit), triangular(limit, 8) << 1, limit)
    assert (angular ^ gaussian) >> 4 & 1  # N=33, outside the radius family.
    sources = {}
    for j in range(1, depth+1):
        cap = limit >> j
        t = bilateral(cap, 1 << (j+1), 1)
        assert t == section(triangular(limit), 1 << j)
        rhs = mult(lambert(cap), t, cap)
        for i, source in sources.items():
            rhs ^= section(source, 1 << (j-i-1))
        assert rhs == section(angular, 1 << j)
        stats["prefix levels"] += 1
        stats["prefix coefficients"] += cap+1
        if j < depth:
            sources[j] = mult(triangular(cap//2, 4) << 1, section(t, 2, 1), cap//2)
    assert sources[1] == section(gaussian, 4)
    cap = limit//16
    assert section(sources[1], 4) == mult(triangular(cap), bilateral(cap, 32, 25, 5), cap)
    for w in range(1, isqrt(x-2)+1, 2):
        target = x-2-w*w
        assert (angular >> (target << depth) & 1) == counts[0, w] % 2
        assert (gaussian >> (target << depth) & 1) == counts[1, w] % 2
        for j, source in sources.items():
            assert (source >> (target << (depth-j-1)) & 1) == counts[j, w] % 2
            stats["label source bits"] += 1


def all_sources(a, stats):
    """Scan the y-coordinate once per valuation for the whole miniature population."""
    x = 2**a
    depth = a-3
    maximum = isqrt(x-2)
    multipliers = np.arange(1, maximum+1, 2, dtype=np.int64)
    roots = np.zeros(x, dtype=np.int64)
    roots[multipliers**2] = multipliers
    counts = np.zeros((depth, maximum+1), dtype=np.int64)
    for j in range(depth):
        modulus = 1 << (depth-j)
        m = np.arange(1, modulus, 2, dtype=np.int64)
        inverse = np.zeros(modulus, dtype=np.int64)
        inverse[(m+(1 << (j+1))*m*m) % modulus] = m
        assert inverse[1::2].all()
        y = np.arange(1, isqrt((x*x-1) >> (j+3))+1, 2, dtype=np.int64)
        residue = inverse[(-y*y) % modulus]
        for k in (-2, -1, 0, 1):
            signed_x = 1+(1 << (j+2))*(residue+k*modulus)
            remainder = (x-1)**2-signed_x**2-(1 << (j+3))*y**2
            assert not (remainder % x).any()
            hits = roots[remainder[remainder > 0]//x]
            counts[j] += np.bincount(hits, minlength=maximum+1)
            stats["lift visits"] += len(y)
        counts[j, 0] = 0
        stats["inverse entries"] += len(m)
        if j == 1:
            stats["Gaussian y visits"] += len(y)
    return counts


def points(n, depth):
    result = [0]*depth
    for offset, multiplier in enumerate((8, 16)):
        for y in range(1, isqrt(n//multiplier)+1):
            square = n-multiplier*y*y
            if isqrt(square)**2 == square:
                valuation = (y & -y).bit_length()-1
                result[offset+2*valuation] += 1
    return result


def boundary(value):
    return value > 0 and (isqrt(value)**2 == value or 2*isqrt(value//2)**2 == value)


def label_checks(a, counts, stats):
    x = 2**a
    for w in range(1, isqrt(x-2)+1, 2):
        n = (x-1)**2-x*w*w
        g = gcd(x-1, w)
        negative = (x-1)//g % 8 in (5, 7)
        actual = counts[:, w].tolist()
        assert not any(boundary(x-2-w*w-(x//4)*i*i-i) for i in (-1, 0, 1))
        assert actual[0] == actual[1]
        assert sum(actual[1:]) % 2 == actual[0] % 2
        assert sum(actual[2::2]) == sum(actual[3::2])
        if negative:
            assert not any(actual[2:])
        else:
            assert not actual[0] and not actual[1]
            stats["wrong primitive sign"] += any(actual[2:])
            stats["mismatched higher levels"] += actual[2::2] != actual[3::2]
        if a <= 13:
            assert points(n, a-3) == actual
            stats["direct counts"] += 1
        stats["labels"] += 1
        stats["imprimitive"] += g > 1
        stats["positive sign"] += not negative
        stats["odd result"] += actual[0] % 2


def address_checks(a, counts, stats):
    for wheel, u in product((1, 7), range(1, 12, 2)):
        slopes = range(1, isqrt(2**a-2)//(wheel*u)+1, 2)
        if not slopes:
            continue
        rows = counts[:, [wheel*u*t for t in slopes]]
        stats["batches"] += 1
        stats["slots"] += len(slopes)
        for level in range(14):
            for start in range(min(1 << level, len(slopes))):
                values = rows[:, start::1 << level].sum(axis=1)
                assert values[0] == values[1] and values[1:].sum() % 2 == values[0] % 2
                stats["subset parities"] += 1


def main():
    stats = Counter()
    for a in range(5, 20, 2):
        counts = all_sources(a, stats)
        if a <= 9:
            prefix_checks(a, counts, stats)
        label_checks(a, counts, stats)
        if a >= 9:
            address_checks(a, counts, stats)
    assert stats["batches"] == 65 and stats["slots"] == 1528
    assert stats["wrong primitive sign"] and stats["mismatched higher levels"]
    print("Euler sections and Gaussian source", dict(stats))


if __name__ == "__main__":
    main()
