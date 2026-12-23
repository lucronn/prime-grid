"""Support and Hasse degree overlap after pairing both input heights."""

from collections import Counter
from math import isqrt

from quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein import factor
from quadratic_line_radius_strip_singular_grid_cmspinoddeislocal import K
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelhasse import pascal


def support():
    checks = tight = naive = 0
    for h in range(1, 5):
        size = 1 << h
        powers, _ = pascal(size)
        for mask in range(1, 1 << size):
            output = largest = 0
            rest = mask
            while rest:
                x = (rest & -rest).bit_length()-1
                output ^= powers[x]
                largest = max(largest, x.bit_count())
                rest &= rest-1
            actual = output.bit_count()
            assert actual*mask.bit_count() >= 1 << largest
            checks += 1
            tight += actual*mask.bit_count() == 1 << largest
            naive += actual < 1 << largest
    print("Pascal bound, equality, ignoring cancellation", checks, tight, naive)


def translated(values, scale, shift, powers):
    total = largest = 0
    length = len(powers)
    for e in values:
        residue = (scale*e+shift) % length
        total ^= powers[residue]
        largest = max(largest, residue.bit_count())
    assert total.bit_count()*len(values) >= 1 << largest
    return total


def overlap(first, second, order):
    d = order
    count = 0
    while True:
        count += (first >> d) & (second >> (order-d)) & 1
        if d == 0:
            return count
        d = (d-1) & order


def averages():
    checks = zero = 0
    for h in range(1, 6):
        length = 1 << h
        powers, _ = pascal(length)
        for target in range(length):
            for order in range(length):
                values = [overlap(powers[u], powers[(target-u) % length], order)
                          for u in range(length)]
                assert sum(values) == length
                checks += 1
                zero += values.count(0)
    print("All means, empty splits", checks, zero)


def matched():
    length = 128
    powers, _ = pascal(length)
    series = factor(63)
    stats = Counter()
    for y in range(2, 129, 2):
        if y % 3 == 0:
            continue
        stats["heights"] += 1
        count = 0
        for j in range((y//2-1)//3+1):
            first = [e for e, _ in series[y//2-1-3*j]]
            second = [e for e, _ in series[j]]
            if not first or not second:
                continue
            assert len(set(first)) == len(first) and len(set(second)) == len(second)
            count += len(first)*len(second)
            stats["matched pairs"] += 1
            for scale in (1, 3):
                for total in (0, 19):
                    data = []
                    for u in range(length):
                        left = translated(first, scale, u, powers)
                        right = translated(second, -3*scale, total-u, powers)
                        hits = overlap(left, right, length-1)
                        data.append(hits)
                        stats["splits"] += 1
                        stats["both large empty"] += (min(left.bit_count(), right.bit_count()) >= 16
                                                      and hits == 0)
                    raw = length*len(first)*len(second)
                    assert sum(data) <= raw
                    stats["strict mean loss"] += sum(data) < raw
                    stats["all splits empty"] += not any(data)
                    stats["raw"] += raw
                    stats["surviving"] += sum(data)
        odd = y >> ((y & -y).bit_length()-1)
        sigma = sum(i for i in range(1, odd+1) if odd % i == 0)
        assert count == y//(2*odd)*sigma
    assert stats["both large empty"] and stats["strict mean loss"]
    print("Paired heights", dict(stats))


def production():
    assert 694*(K+4)+1000 < 1000*(1 << 27)
    deviation = K//2-83_000_000
    assert 2000*deviation**2 > 1040*694*K
    assert 2*(K+8) < 1 << 40
    third = 1+7*27
    bad = 40+(3+3*27-1040)//2
    print("Third, address bound offsets, charging 512 and 224", third, bad,
          bad+512, bad+224)
    assert third-224 < -30 and bad+224 < -200
    assert 175*826 > 128000
    print("Count of pairs, each support, factor total exponents",
          K-5-448, 83_000_000-224, K-5-448+83_000_000-224)


if __name__ == "__main__":
    support()
    averages()
    matched()
    production()
