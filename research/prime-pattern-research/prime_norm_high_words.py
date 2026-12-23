"""A stride per adaptive path for cyclic tests on selected quadratic words."""

from collections import Counter
from itertools import combinations, product

from prime_norm_high_square import value


def stride_bits(levels, half_gap):
    for j in range(0, (len(levels)+1)*half_gap, half_gap):
        if all(h <= 2*j or h >= 2*(j+half_gap) for h in levels):
            return j
    raise AssertionError("all stride choices blocked")


def grids():
    stats = Counter()
    for s, spacing in ((1, 3), (2, 4), (3, 6)):
        gap = 2*spacing
        assert gap > 2*s
        for k in range(1, 4):
            for levels in combinations(range(1, 3*gap+2), k):
                j = stride_bits(levels, spacing)
                assert j <= k*spacing and j % spacing == 0
                stats["sets"] += 1
                stats["last required"] += j == k*spacing
            blockers = [1+gap*i for i in range(k+1)]
            for i in range(k+1):
                assert i*gap < blockers[i] < (i+1)*gap
                assert sum(i*gap < h < (i+1)*gap for h in blockers) == 1
            assert stride_bits(blockers[:-1], spacing) == k*spacing
            stats["full obstruction"] += 1
    print("stride grids", dict(stats))


def panels():
    stats = Counter()
    for s, spacing in ((1, 3), (2, 4), (3, 6)):
        error_bits = 2*spacing-2*s-1
        for j, a, b, start in product((0, spacing, 2*spacing), (-2, -1, 1, 2),
                                       (-7, 0, 11), (-9, 0, 13)):
            poly = (a, b, -17)
            stride = 1 << j
            z0 = value(poly, start)
            slope = (2*a*start+b)*stride
            for t in range(1 << s):
                z = value(poly, start+stride*t)
                line = z0+slope*t
                assert z-line == a*(stride*t)**2
                for h in (max(1, 2*j), 2*j+1, 2*j+2, 2*(j+spacing), 2*(j+spacing)+3):
                    modulus = 1 << h
                    if h <= 2*j:
                        assert z % modulus == line % modulus
                        stats["low"] += 1
                    elif h >= 2*(j+spacing):
                        assert abs(z-line)*(1 << error_bits) <= modulus
                        stats["high"] += 1
                    else:
                        stats["false low"] += z % modulus != line % modulus
                    for origin in (z0, -7, modulus-1):
                        for size in (0, 1, modulus//2, modulus-1, modulus):
                            r = (z-origin) % modulus
                            yes = (z-origin)//modulus - (z-origin-size)//modulus
                            assert yes == (r < size)
                            assert ((z-origin-size) % modulus < modulus-size) == (not yes)
                            stats["thresholds"] += 1
                            stats["ties"] += r in (0, size)
                            stats["wrapped"] += origin % modulus + size > modulus
    assert stats["false low"] and stats["ties"] and stats["wrapped"]
    print("quadratic words", dict(stats))


def physical():
    H, coefficient_bits, error_bits = 114094290, 1000000, 8094290
    for k, s, rank in ((1, 52500000, 50000), (2, 34000000, 29000),
                       (4, 19000000, 12000), (8, 8500000, 500)):
        gap = 2*s+coefficient_bits+error_bits
        assert gap % 2 == 0
        spacing = gap//2
        last = k*spacing
        assert last+s <= H
        assert stride_bits([1+gap*i for i in range(k)], spacing) == last
        overhead = 800+4+12+4*rank.bit_length()
        lattice = s-1-(2*rank+1).bit_length()-8000000-overhead*rank
        holes = min(error_bits, s)-4-rank.bit_length()-8000000
        assert min(lattice, holes) >= 24
        print("scales, rank, block, largest stride exponent, lattice and hole slack",
              k, rank, s, last, lattice, holes)


if __name__ == "__main__":
    grids()
    panels()
    physical()
