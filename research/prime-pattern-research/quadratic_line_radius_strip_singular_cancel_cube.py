"""Independent vertices, flat counts and finite prime budgets for the product mask."""

from collections import Counter
from fractions import Fraction as F
from functools import reduce
from itertools import combinations
from math import comb, gcd, lcm
from operator import xor

from flint import fmpz, fmpz_mat

from quadratic_line_radius_code import artin_schreier_basis
from quadratic_line_radius_strip_riesel import half_ladder, trace_ladder
from quadratic_line_radius_strip_singular_hecke import divisor_mark
from quadratic_line_radius_strip_singular_homogeneous_iid import price
from quadratic_line_radius_strip_singular_homogeneous_margin import (
    FALSE, HIGH, LOW, START, Y, down,
)
from quadratic_line_radius_strip_singular_one_word import decode
from quadratic_line_radius_strip_singular_riesel_window import gap
from theta_decode import Field, powers


def class_counts(t):
    """Columns modulo complementation, including the unconstrained constant type."""
    def onto(k):
        return sum((-1)**j*comb(k, j)*(k+1-j)**t for j in range(k+1))

    totals = {
        4: 5*onto(4)+9*onto(5)+7*onto(6)+onto(7),
        5: 12*onto(5),
        6: 30*onto(4),
        8: 29*onto(3),
    }
    assert all((v << t) % 24 == 0 for v in totals.values())
    return Counter({s: (v << t)//24 for s, v in totals.items() if v})


def credit(size):
    return F(12, (size-1)*(size-2))


def chord(size, shift):
    base = credit(size+shift)
    slope = base-credit(size+shift+1)
    return base+shift*slope, slope


def joint(k):
    if k == 1:
        return LOW, HIGH
    # No more than 26 distinct prime divisors outside the original wheel.
    slack = F(1, 2**240)
    lower = (1-F(k*26, Y))*LOW**k-slack
    upper = (1+F(1, Y))**(k*26)*HIGH**k+slack
    assert 0 < lower < upper
    return lower, upper


def bounds():
    assert 166_085_108+START+170+300 < 332_192_807
    assert 166_096_800+670+10+500 < START
    assert 166_096_416+30+350 < 166_096_800
    # A five-column minor includes the unscaled translation column.
    assert 4*165+7 < 670 and 670//25 == 26
    print("Five input bytes", 5*START//8)
    for t in (22, 23, 24):
        slots = 2**t
        assert slots <= 2**24+1
        counts = class_counts(t)
        basic = slots*LOW-comb(slots, 2)*joint(2)[1]-slots*FALSE
        print("Dimension, flat counts", t, dict(counts))
        print("Basic, price", down(basic), price(2, slots//2)[:2])
        for shift in range(3):
            net = basic
            for size, number in sorted(counts.items()):
                scale, slope = chord(size, shift)
                bonus = scale*joint(4)[0]-slope*(slots-size)*joint(5)[1]
                net += number*max(bonus, 0)
                if size == 4:
                    clean = net
            print("Chord, clean, all", shift, down(clean), down(net))
            if t == 23 and shift == 1:
                alternate = net-slots*joint(2)[1]
                print("46-bit floor", down(alternate))
                assert alternate > F(".54")


def vertices(t):
    return [[(v >> i) & 1 for i in range(t)] for v in range(2**t)]


def projected(points, exponents):
    return fmpz_mat([[1]+[sum(bit << (j*i) for i, bit in enumerate(row)) for j in exponents]
                     for row in points])


def finite_flats(t):
    cube = vertices(t)
    flats = {}
    census = Counter()
    failed = independent = 0
    for k in (4, 5):
        for selection in combinations(range(2**t), k):
            points = [cube[i] for i in selection]
            rows = [[1]+row for row in points]
            if fmpz_mat(rows).rank() < k:
                continue
            independent += 1
            assert projected(points, range(2, k+1)).det() != 0
            if projected(points, range(k-1)).det() == 0:
                failed += 1
            if k == 4:
                bits = sum(1 << i for i, v in enumerate(cube) if fmpz_mat(rows+[[1]+v]).rank() == 4)
                flats[selection] = bits
                census[bits.bit_count()] += 1
    assert census == class_counts(t)
    print("Dimension, census, independent, failed exponents", t, dict(census), independent, failed)
    return flats


def subset_checks(t, flats):
    scale = lcm(*(i*(i-1) for i in range(2, 14)))
    rules = {s: [tuple(int(scale*x) for x in chord(s, j)) for j in range(3)] for s in (4, 5, 6, 8)}
    checked = failure = 0
    for k in range(1+(8 if t == 3 else 6)):
        for selected in combinations(range(2**t), k):
            mask = sum(1 << i for i in selected)
            base = scale*(k-comb(k, 2))
            cap = scale*int(1 <= k <= 2)
            tested = [base]*3
            wrong = base
            for quartet in combinations(selected, 4):
                flat = flats.get(quartet)
                if flat is None:
                    continue
                outside = (mask & ~flat).bit_count()
                for j, (intercept, slope) in enumerate(rules[flat.bit_count()]):
                    tested[j] += intercept-slope*outside
                wrong += scale*(2-outside)
            assert max(tested) <= cap
            failure += wrong > cap
            checked += 1
    assert failure > 0
    print("Subsets, failures ignoring extra vertices", checked, failure)


def column_counts():
    # Each pattern is a column of four bits with its last bit normalized to zero.
    mask_count = Counter({0: 1})
    sizes = {}
    for mask in range(128):
        cols = [j for j in range(1, 8) if mask & (1 << (j-1))]
        rows = [[1]+[(j >> i) & 1 for j in cols] for i in range(4)]
        if fmpz_mat(rows).rank() < 4:
            continue
        sizes[mask] = sum(fmpz_mat(rows+[[1]+row]).rank() == 4 for row in vertices(len(cols)))
    assert Counter(sizes.values()) == {4: 22, 5: 12, 6: 30, 8: 29}
    for t in range(1, 7):
        updated = Counter(mask_count)
        for mask, number in mask_count.items():
            for j in range(7):
                updated[mask | (1 << j)] += number
        mask_count = updated
        census = Counter()
        for mask, size in sizes.items():
            census[size] += mask_count[mask]*2**t
        assert census == Counter({s: 24*c for s, c in class_counts(t).items()})
    print("Independent masks", len(sizes), "dimensions checked", t)


def miniature(heights):
    f = Field(8)
    alpha = f.generator(17)
    tags = powers(f, alpha, 17)
    basis = artin_schreier_basis(f)
    stats = Counter()
    for a in heights:
        D = 2**a
        m = 15*D
        C = 8*m+D*(2*pow(D, -1, 15) % 15)-1
        for t in (3, 4):
            full = 2**t-1
            Q = 17*2**t
            for choice in (0, 1, 2, 4, 8, 15):
                directions = []
                polynomial = {0: 1}
                for i in range(t):
                    offset = sum(2**(j*i) for j in range(2, 6) if choice & (1 << (j-2)))
                    step = 2**i+Q*offset
                    assert gcd(step, 2**t) == 2**i and step > sum(directions)
                    directions.append(step)
                    polynomial.update({k+step: f.mul(x, tags[2**i]) for k, x in polynomial.items()})
                assert len(polynomial) == 2**t
                for u in range(2):
                    end = u+sum(directions)
                    actual, twisted, expected = 0, 0, []
                    for v in range(2**t):
                        pos = u+sum(x for i, x in enumerate(directions) if v & (1 << i))
                        label = C+m*pos
                        assert label % 24 == 7 and label % 5 == 1 and label < D**3//4
                        assert (pos-u) % Q == v and polynomial[end-pos] == tags[full-v]
                        prime = bool(fmpz(label).is_prime())
                        multiplier = (label+1)//D
                        assert (not trace_ladder(a, multiplier, label) and gap(a, multiplier)) == prime
                        assert (not half_ladder(a, multiplier, label) and gap(a, multiplier)) == prime
                        bit = divisor_mark(label)
                        assert not prime or bit
                        stats["visits"] += 1
                        stats["primes"] += prime
                        stats["extras"] += bit and not prime
                        if bit:
                            actual ^= polynomial[end-pos]
                            twisted ^= tags[(-pos) % 17]
                            expected.append(tags[full-v])
                    assert actual == reduce(xor, expected, 0) == f.mul(tags[end % 17], twisted)
                    if len(expected) <= 2:
                        assert decode(f, basis, actual) == set(expected)
                        stats["decoded"] += 1
                    stats["draws"] += 1
    print("Heights", heights, dict(stats))


if __name__ == "__main__":
    bounds()
    column_counts()
    for depth in (3, 4):
        subset_checks(depth, finite_flats(depth))
    miniature((19, 21))
    miniature((23, 25))
