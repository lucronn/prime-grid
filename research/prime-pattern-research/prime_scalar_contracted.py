"""Bounds and finite controls for fitting the two slot-contracted endpoint words."""

from collections import Counter
from fractions import Fraction as F
from functools import reduce
from itertools import combinations, product
from math import comb, factorial, gcd, lcm, prod
from operator import xor

from prime_cube_compact import LOG_HI, LOG_LO
from prime_row_origin import H, K_LOG
from prime_row_shared import LENGTH
from prime_scalar_intervals import hit_counts
from structure import primes_through
from theta_decode import Field, powers


def first_pairs():
    stats = Counter()
    for m in (30, 210):
        for angular in (m, 11*m):
            moduli = []
            for n in range(19, 5000, 18):
                value = n*(n+6)*(n+12)
                if gcd(value, m*angular) == 1:
                    moduli.append(value)
                    if len(moduli) == 4:
                        break
            assert len(moduli) == 4
            for left, right in combinations(moduli, 2):
                common = gcd(left, right)
                a = hit_counts(left, common)
                b = hit_counts(right, common)
                joint = F(sum(x*y for x, y in zip(a, b)), lcm(left, right))
                centered = joint-F(3, 4)*(F(sum(a), left)+F(sum(b), right))+F(9, 16)
                assert abs(centered) <= F(common**2, left*right)
                stats["expanded pairs"] += 1
                stats["nonproduct"] += joint != F(sum(a)*sum(b), left*right)
    for left, right in combinations(range(3, 42, 2), 2):
        common = gcd(left, right)
        a = hit_counts(left, common)
        b = hit_counts(right, common)
        direct = sum(8*min(z % left, left-z % left) > left and
                     8*min(z % right, right-z % right) > right
                     for z in range(lcm(left, right)))
        assert sum(x*y for x, y in zip(a, b)) == direct
        stats["direct grids"] += 1
    print("triple grids", dict(stats))


def endpoint(tags, base, slope, denominator):
    return reduce(xor, (tag for i, tag in enumerate(tags)
                        if (base+i*slope)//denominator % 2), 0)


def suffix_tests():
    stats = Counter()
    for length, phases in ((3, (1,)), (7, (1, 3)), (15, (1, 7))):
        field = Field(length.bit_length())
        for phase in phases:
            root = field.power(field.generator(), phase)
            tags = powers(field, root, length)
            suffix = [reduce(xor, tags[j:], 0) for j in range(length)]
            assert len(set(suffix)) == length and suffix[0] == 0
            linear = reduce(xor, tags[1::2], 0)
            assert linear == field.inverse(1 ^ root)
            for n in range(4*length+1, 12*length+1):
                for inc in range(1, n):
                    if not n <= 4*inc*length < 2*n:
                        continue
                    masses = Counter()
                    for base in range((7*n+7)//8, n):
                        wrap = (n-base+inc-1)//inc
                        assert 1 <= wrap < length
                        got = endpoint(tags, base, inc, n)
                        assert got == suffix[wrap]
                        assert endpoint(tags, base+n, inc+n, n) == got ^ linear
                        masses[got] += 1
                        stats["strip cases"] += 1
                        if 32*length*inc < 9*n:
                            stats["narrow cases"] += 1
                    assert max(masses.values()) <= inc
                    stats["mass checks"] += 1
                for inc in range(1, n):
                    base = n-1
                    if (base+(length-1)*inc)//n == 2:
                        got = endpoint(tags, base, inc, n)
                        assert got != suffix[1]
                        stats["second wrap errors"] += 1
            if length <= 7:
                grid = Counter()
                for a, b, c, d in product(range(4), repeat=4):
                    values = tuple(endpoint(tags, a+b*r, c+d*r, 4) for r in range(4))
                    shifted = tuple(endpoint(tags, 2*(a+b*r)+1, 2*(c+d*r), 8) for r in range(4))
                    assert shifted == values
                    grid[values] += 1
                    stats["grid points"] += 1
                planes = 10*length*(length+1)
                assert len(grid) <= sum(comb(planes, i) for i in range(5))
                stats["distinct grid words"] += len(grid)
    assert stats["second wrap errors"] and stats["narrow cases"]
    field = Field(21)
    root = field.generator()
    for phase in (1, 3):
        point = field.power(root, phase)
        assert field.power(point, LENGTH) == 1
        assert all(field.power(point, LENGTH//p) != 1 for p in (7, 127, 337))
    print("suffix controls", dict(stats))


def patterns():
    q, length = 24, LENGTH
    h = prod(primes_through(q))
    assert h < 2**28 and q*h < 2**33
    assert 300*length*(length+1) < 2**51
    assert q*2**33*length*(length+1) < 2**80
    # In a small parameter box each of the m*l terms has at most one crossing.
    for width in range(1, q+1):
        terms = width*length
        chambers = sum(comb(terms, j) for j in range(5))
        assert 16*chambers < terms**4
        assert 1024*terms**2*chambers < 64*width**6*length**6
    atom = F("2.26")/length
    assert (F(9, 32*length)+F(1, 2**100))/(F(1, 8)-F(1, 2**100)) < atom
    risks = []
    for pieces, matches in ((1, 10), (2, 18), (3, 24)):
        count = (64*(q//pieces)**6*length**6)**pieces
        risks.append(comb(q-1, pieces-1)*comb(q, matches)*count*atom**matches)
    risks.append(comb(q, 19)*2**320*atom**19)
    assert sum(risks) < F(1, 32)
    print("fit risks, 1/2/3 ordinary pieces and one filtered-rank piece", *map(float, risks))


def rough_bounds():
    height, span, q = 3_000_000, 70_000, 24
    inverse = F("1.782")*100*LOG_HI*(1+1/(2*(100*LOG_LO)**2))
    small = prod(F(p, p-1) for p in primes_through(q))
    assert inverse < 124 and small > 6
    assert 124 < 6*sum(F(73, q)**j/factorial(j) for j in range(18))
    defect = F(29, 10)*q*q*(F(1, 29**2)+F(1, 58))
    assert defect < 31 and 104 < 151*LOG_LO
    assert F(73**512, factorial(512)) < F(1, 2**512)
    assert F(73**511, factorial(511)) < F(1, 2**511)
    end = 512*2**(105*511)
    minimum = F(1, 2**151)
    retained = 2**span*(minimum-F(1, 2**512))-end
    assert retained > 2**69820
    # The relative upper bound for one additional prime is worst at the density floor.
    unlucky = q*((2**(span-100)+1)*(minimum+F(1, 2**511))+end)
    assert unlucky/retained < F(1, 2**94)
    assert q*30001 < 2**20 and H < 100*2**22
    assert 2**22*(F(1, 2**93)+F(1, 2**26)) < F(1, 8)
    shared = (span+5)*q
    assert height-shared > 1_300_000
    assert 2*q*(height+1)+1_300_000 < K_LOG-35
    assert q*LENGTH < 2**26
    assert 2**(span+1)*F(1, 2**1_200_000) < F(1, 2**100)
    slope_log = 69820-26*q
    usable_log = slope_log-2
    hard_log = usable_log-73
    assert F(1, 2)-2**22*(F(1, 2**93)+F(1, 2**26)) > F(1, 4)
    assert (F(1, 8)-F(1, 2**100))**q*F(31, 32) > F(1, 2**73)
    assert 2**73+8 < 2**74
    risk = F(2**74, 2**slope_log)+F(16*8, 2**hard_log)/F(".803")
    assert risk < F(1, 2**69090)
    assert span+33+21+1-height < -2_929_900
    print("inverse, log defect, mean log floors, tuples per read exponent",
          float(inverse), float(defect), slope_log, hard_log, hard_log-1)


if __name__ == "__main__":
    first_pairs()
    suffix_tests()
    patterns()
    rough_bounds()
