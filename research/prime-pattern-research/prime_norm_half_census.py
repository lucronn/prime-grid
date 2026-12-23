"""Ordered collisions after the simultaneous signed norm lift."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd, prod

from prime_norm_half_jump import first, second


def inputs(p, common, width, height, base):
    period = (4 << (2*p))//common
    return [((value-base)//common % period, r, s)
            for r in range(-width//2, width//2)
            for s in range(-height//2, height//2)
            if ((value := first(r)+second(s))-base) % common == 0]


def overlap(length, offset):
    return -length//2 + max(0, -offset), length-abs(offset)


def occurrences(start, length, residue, step):
    return (start+length-1-residue)//step - (start-1-residue)//step


def from_shifts(p, common, width, height, base, key, stats):
    q = 4 << (2*p)
    inverse_g = {first(x) % common: x for x in range(common)}
    inverse_h = {second(x) % common: x for x in range(common)}
    factor = Counter()
    for a in range(1-width//key, width//key):
        for b in range(1-height//key, height//key):
            if not a or not b or (a & -a) != (b & -b):
                continue
            two = a & -a
            x, y = a//two, b//two
            if (x+y) % 4:
                continue
            step = q//(4*key*two)
            coefficient = 12*y*pow(x, -1, step) % step
            offset = -((x+9*y+key*two*(2*x*x+24*y*y))//4)*pow(x, -1, step) % step
            lo, w = overlap(width, key*a)
            bottom, h = overlap(height, key*b)
            if step <= common:
                roots = [r for r in range(step)
                         if (r+coefficient*inverse_h[(base-first(r)) % common]-offset) % step == 0]
                assert len(roots) == 1
                count = sum(occurrences(bottom, h, inverse_h[(base-first(r)) % common], common)
                            for r in range(lo+(roots[0]-lo) % step, lo+w, step))
                stats["base longer"] += 1
            else:
                roots = [s for s in range(common)
                         if (inverse_g[(base-second(s)) % common]+coefficient*s-offset) % common == 0]
                assert len(roots) == 1
                count = sum(occurrences(lo, w, (offset-coefficient*s) % step, step)
                            for s in range(bottom+(roots[0]-bottom) % common, bottom+h, common))
                stats["shift longer"] += 1
            assert abs(count*common*step-w*h) <= w*common+h*step+common*step
            factor["numerator"] += w*h*two
            stats["rounding"] += count*common*step != w*h
            if count:
                factor[key*a, key*b] = count
    numerator = factor.pop("numerator", 0)
    assert 4*numerator*key**2*height == (width*height)**2*(height-key)
    return factor


def histogram(data, key):
    by_anchor = {}
    for a, r, s in data:
        by_anchor.setdefault((a, r % key), []).append((r, s))
    return by_anchor


def comparisons():
    stats = Counter()
    for p in range(3, 7):
        size = 2**p
        width, height = 4*size, 2*size
        for common in (size, 2*size):
            period = 4*size*size//common
            base = common//2-1
            data = inputs(p, common, width, height, base)
            assert len(data) == width*height//common
            for j in range(1, common.bit_length()):
                key = 2**j
                groups = histogram(data, key)
                truth = Counter((r1-r, s1-s) for g in groups.values()
                                for r, s in g for r1, s1 in g if r != r1)
                assert truth == from_shifts(p, common, width, height, base, key, stats)
                assert sum(truth.values()) == sum(len(g)*(len(g)-1) for g in groups.values())
                stats["panels"] += 1
                stats["ordered"] += sum(truth.values())
                tables = [[len(groups.get((a, x), ())) for a in range(period)] for x in range(key)]
                for values in tables:
                    total = sum(values)
                    assert total*common*key == width*height
                    for gap in (1, 2, 3):
                        g = gcd(gap, period)
                        # Each start sees the entire permitted coset of the second anchor.
                        for a in range(g):
                            assert g*sum(values[a::g]) == total
                        stats["key and gap"] += 1
                        if key <= 4 and p <= 5:
                            exact = sum(v*values[(a+gap*t) % period] for a, v in enumerate(values)
                                        for t in range(period))
                            assert exact == total**2
                            stats["slope products"] += period**2
                        stats["fixed alias errors"] += period*sum(v*v for v in values) != total**2
            short = inputs(p, common, width-2, height-2, base)
            stats["short mean errors"] += len(short)*common != (width-2)*(height-2)
    print("difference and slope checks", dict(stats))
    assert stats["shift longer"] and stats["rounding"] and stats["fixed alias errors"]


def three_rows():
    stats = Counter()
    data = inputs(3, 16, 32, 16, 7)
    period = 16
    for key in (2, 8, 16):
        groups = histogram(data, key)
        count = [[len(groups.get((a, x), ())) for x in range(key)] for a in range(period)]
        single = sum(v*(v-1) for row in count for v in row)
        total = sum(map(sum, count))
        pairs = same = occupied = by_row = 0
        for stride in range(period):
            for x in range(key):
                lists = [[sum(count[(a+i*stride) % period][x] for i in range(n))
                          for a in range(period)] for n in (4, 2)]
                for values in lists:
                    assert sum(values)*key in (4*total, 2*total)
                for left, b, c in product(lists[0], lists[1], lists[1]):
                    z = left+b+c
                    pairs += z*(z-1)
                    same += left*(left-1)+b*(b-1)+c*(c-1)
                    occupied += z > 0
                    by_row += (left > 0)+(b > 0)+(c > 0)
        samples = period**4
        mean = 8*total//period
        assert key*pairs == 8*single*period**3*key+56*total**2*period**2
        assert key*same == 8*single*period**3*key+16*total**2*period**2
        for f2, seen in [(pairs, occupied), (same, by_row)]:
            assert 2*(mean*samples-seen) <= f2
            assert seen*(f2+mean*samples) >= (mean*samples)**2
        stats["draws at depth"] += samples
        stats["occupied shared"] += occupied
        stats["occupied by row"] += by_row
    print("three rows", dict(stats))


def physical():
    k, p = 166096420, 110730954
    # Even this much of the odd wheel suffices for the endpoint-rounding estimate.
    small = prod(i for i in range(3, 101, 2) if all(i % d for d in range(2, i)))
    assert small.bit_length() > 64
    m_high = k-small.bit_length()-457-4
    m_low = 117521795
    b_min = 2*p-k+512
    assert m_high+21 < k-3
    assert 2*p+2-m_low <= k+368
    assert 2*p-b_min == k-512
    assert 2*p-k+3 > 3
    assert (k-2)-(2*p-b_min) == 510
    d_ratio = Fraction(1, 2**510)
    assert m_high < k-3-510
    assert 4*d_ratio+4*d_ratio**2 < Fraction(1, 2**507)
    assert 5*d_ratio+4*d_ratio**2 < Fraction(1, 2**507)
    r = 23+(k-2)+(k-3)-(2*p+2)
    assert r == p-6 and b_min <= r-128 and r+128 <= m_low
    assert 4**2+2*2**2 == 24 and Fraction(24, 8**2) == Fraction(3, 8)
    assert Fraction(3, 1024)*(1+Fraction(1, 2**430)) < Fraction(293, 100000)
    print("first b, log2 mean total, last b at least", b_min, r, m_low)


if __name__ == "__main__":
    physical()
    comparisons()
    three_rows()
