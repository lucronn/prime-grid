"""Binary moments per dyadic address, and the four-position price."""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from math import comb, prod
from random import Random

from quadratic_line_radius_strip_singular_grid_cmspinoddeisread import (
    B, M, U, coefficients, factor, moments, recover, tag,
)
from quadratic_line_radius_strip_singular_grid_cmspinoddmaskprice import R
from theta_decode import Field


SLOTS = 126541687
EDGE = 94906265
LEVEL = 72000000
CHECKS = 16


def exp_upper(x):
    """Positive series, bounded geometric remainder for 0 <= x < 20."""
    assert 0 <= x < 20
    term = total = F(1)
    for k in range(1, 20):
        term *= x/k
        total += term
    return total+term*x/(20-x)


def costs():
    area = M+U-8*B-2
    divisor_bits = (2*R+14)//20
    mixed = 6+F(2*LEVEL+(72**2-1)*27+26+divisor_bits-area, 2)
    axis = 5+72*27+U+1-area
    plain = 5+2*LEVEL+71*27-area
    assert max(mixed, axis, plain) < -22000
    print("Area, mixed, axis, constant exponents", area, float(mixed), axis, plain)
    small = [p for p in range(7, 258) if p % 8 in (1, 7)
             and all(p % j for j in range(2, p) if j*j <= p)]
    tail = sum(F(1, p*(p-2)) for p in small)+(F(1, 256)+F(1, 257))/2
    assert tail < F(43, 1000)
    active = F(277, 100)
    inv = exp_upper(active+2*tail)
    average = [exp_upper((2+4*r)*tail) for r in range(3)]
    mass = [exp_upper((2*r-1)*active+2*tail) for r in (1, 2)]
    fourth = prod(1-F(2, p)+F(14, p*p) for p in small)
    fourth_mass = prod(1+F(10, p)+F(2, p*p) for p in small)
    gamma = F(6232, 10000)*F(6931, 10000)/2
    base = (F(1154, 1000)/(gamma*(LEVEL-80)))**4/(1-F(1, B))**48
    base *= 1+F(1, 1 << 256)

    def triples(size):
        return (size*average[0]*(size*average[1]+2*mass[0]*inv)
                *(size*average[2]+2*mass[1]*inv))

    collision = base*inv*triples(SLOTS)
    above = (SLOTS*(F(1154, 1000)*F(1071, 1000)*F(4, B-4)
                    /F(159817727206008, 10**7)+F(3, 1 << 64)+F(28, 1 << 96)
                    +F(1, 1 << 120))+F(1, 1 << 220))
    print("Reciprocal squared tail, wheel inverse, averages and masses",
          float(tail), float(inv), list(map(float, average)), list(map(float, mass)))
    print("Four-XOR and large-square losses", float(collision), float(above))
    print("Partial fourth slot mean and mass", float(fourth), float(fourth_mass))
    first = F(1927089620, 10**9)
    second = F(4342115430, 10**9)
    raw = F(64030093622, 10**11)
    late = F(104579, 10**9)
    common = F(3953127, 10**9)
    for capacity in (10, 12):
        slope = max(F(z*(7-z), 12*(capacity+1-z)) for z in range(1, 7))
        start = (6*first-second)/12-raw*slope-late-common
        for depth in range(6, 10):
            bins = 1 << depth
            width = SLOTS//bins+2
            overload = base*inv*triples(width)*width*bins
            splits = 1+(depth-1)*(capacity//4)
            hashing = F(splits, 1 << CHECKS)
            net = start-collision-overload-above-F(1, 1 << 200)
            assert (net-hashing > F(1, 2)) == (depth >= (9 if capacity == 10 else 8))
            print("Cap, depth, reads, overload, full and checked floors",
                  capacity, depth, splits+1, float(overload), float(net), float(net-hashing))
    start = (6*first-second)/12-raw/8-late-common
    for depth in range(6, 10):
        bins = 1 << depth
        width = SLOTS//bins+2
        overload = base*inv*triples(width)*(fourth*width+2*fourth_mass)*bins
        net = start-collision-overload-above-F(1, 1 << 200)
        hashing = F(2*depth-1, 1 << CHECKS)
        print("Single path, depth, reads, overload, full and checked floors, days",
              depth, depth+1, float(overload), float(net), float(net-hashing),
              [budget/(depth+1) for budget in (180.70372, 203.84772)])
        if depth == 9:
            assert net-hashing > F(1, 2)


@cache
def worst_branch(z, f):
    if z+f > 11 or z == 0:
        return F(0)
    if z+f <= 3:
        return F(1)
    result = F(1)
    for a, b in product(range(z+1), range(f+1)):
        children = ((a, b), (z-a, f-b))
        if (0, 0) in children:
            continue
        if any(primes and primes+false <= 3 for primes, false in children):
            continue
        scores = [worst_branch(*row) for row in children if sum(row) > 3]
        result = min(result, sum(scores)/len(scores))
    return result


def check_branch():
    counts = Counter()
    for z, f in product(range(16), repeat=2):
        lower = F(z*(7-z), 12)-F(f, 8)
        score = worst_branch(z, f)
        assert score >= lower
        counts["counts"] += 1
        counts["ties"] += score == lower
        counts["slope 1/9 fails"] += score < lower+F(f, 72)
    assert worst_branch(4, 4) == F(1, 2) and counts["slope 1/9 fails"]
    print("Uniform overfull branch", dict(counts))


def local(primes):
    checked = Counter()
    for p in primes:
        rho = next(i for i in range(p) if i*i % p == 2)
        for slots in ((0,), (0, 1), (0, 2*rho, p), (0, 1, 2, 3), (0, p, 2*p, 3*p)):
            alive = sum(all((2*y*y-(x+i)**2) % p for i in slots)
                        for x, y in product(range(p), repeat=2))
            assert alive == (p-len({i % p for i in slots}))**2
            checked["large complete"] += 1
        for y in (1, 1+p):
            modulus = p*p
            bad = {x for x in range(modulus)
                   if (2*y*y-x*x) % p == 0 and (2*y*y-x*x) % modulus}
            assert len(bad) == 2*(p-1)
            for slots in ((0,), (0, 1), (0, 2*rho), (0, p)):
                previous = set().union(*({(x-i) % modulus for x in bad} for i in slots))
                for offset in range(p):
                    blocked = {(x-offset) % modulus for x in bad}
                    remaining = modulus-len(previous)
                    numerator = modulus-len(previous | blocked)
                    mass = sum(2*((i-offset) % p == 0)+((i-offset-2*rho) % p == 0)
                               +((i-offset+2*rho) % p == 0) for i in slots)
                    assert numerator*modulus <= remaining*(modulus-2*(p-1)+p*mass)
                    checked["frozen conditional"] += 1
    print("Prime range and local counts", primes, dict(checked))


def matrix(indices):
    # Full symmetric array for checking. Only 407 distinct entries are needed.
    result = 0
    for i in indices:
        vector = 1+2*tag(i)
        for bit in range(29):
            if vector >> bit & 1:
                result ^= vector << (29*bit)
    return result


def rank(value):
    pivots = {}
    for _ in range(29):
        row = value & ((1 << 29)-1)
        value >>= 29
        while row and row.bit_length() in pivots:
            row ^= pivots[row.bit_length()]
        if row:
            pivots[row.bit_length()] = row
    return len(pivots)


def unique_pairs(indices):
    return len({a ^ b for a, b in combinations(indices, 2)}) == comb(len(indices), 2)


def ambiguity(field, rng):
    cube = [3*(a+4*b+16*c) for a, b, c in product(range(2), repeat=3)]
    assert matrix(cube) == 0
    stats = Counter()
    for subset in combinations(cube, 4):
        other = [i for i in cube if i not in subset]
        assert matrix(subset) == matrix(other)
        assert moments(field, subset, 3) == moments(field, other, 3)
        stats["rank "+str(rank(matrix(subset)))] += 1
        mask = rng.getrandbits(28)
        for bit in (0, 1):
            values = []
            for group in (subset, other):
                value = 0
                for i in group:
                    if (tag(i) & mask).bit_count() % 2 == bit:
                        value ^= 1+2*tag(i)
                values.append(value)
            assert values[0] == values[1]
            stats["projected bins"] += 1
        if unique_pairs(subset):
            assert rank(matrix(subset)) == 4
            assert matrix([i for i in subset if not i % 2]) != matrix(
                [i for i in other if not i % 2])
    assert matrix(cube[:3]) == matrix(cube[3:]) and not unique_pairs(cube[3:])
    for m in range(4, 13):
        if m != 11:
            assert comb(m, 2) > (1 << ((m+3)//2-1))-1
    print("Single-root ambiguity", dict(stats))


def projections(value, checks):
    return sum(((value & mask).bit_count() & 1) << k for k, mask in enumerate(checks))


def adaptive(field, indices, checks, depth, stats):
    """Simulate one read per split. Track the actual tuple only as a test oracle."""
    def read(items):
        return moments(field, items, 3), projections(matrix(items), checks)

    pending = [(indices, 0, read(indices))]
    result = []
    calls = 1
    while pending:
        items, d, (odd, value) = pending.pop()
        candidate = recover(field, odd)
        small = candidate is not None and projections(matrix(candidate), checks) == value
        assert small == (len(items) <= 3) == (rank(matrix(items)) <= 3)
        if small:
            assert candidate == sorted(items)
            result.extend(candidate)
            continue
        assert d < depth
        left = [i for i in items if not (i >> d & 1)]
        right = [i for i in items if i >> d & 1]
        left_odd, left_value = read(left)
        right_odd = [u ^ v for u, v in zip(odd, left_odd)]
        pending.append((left, d+1, (left_odd, left_value)))
        pending.append((right, d+1, (right_odd, value ^ left_value)))
        calls += 1
    assert sorted(result) == sorted(indices)
    assert calls <= 2+(depth-1)*(12//4)
    stats["roots"] += 1
    stats["vectors"] += calls
    stats["max vectors"] = max(calls, stats["max vectors"])


def planted(field, rng):
    stats = Counter()
    checks = [rng.getrandbits(29*29) for _ in range(CHECKS)]
    for count in range(13):
        indices = [3*i for i in rng.sample(range(-30000000, 30000001), count)]
        assert unique_pairs(indices)
        assert matrix(indices+[19, 19, -37, -37]) == matrix(indices)
        adaptive(field, indices, checks, 8, stats)
    # Two near-maximal trees with all groups splitting at their last allowed bit.
    for depth, groups in ((8, 3), (9, 2)):
        indices = [3*(j+(2*h+bit)*(1 << (depth-1)))
                   for j in range(groups) for bit in range(2)
                   for h in rng.sample(range(-10000, 10001), 2)]
        assert unique_pairs(indices)
        adaptive(field, indices, checks, depth, stats)
    print("Planted trees", dict(stats))


def sections(series, centers):
    stats = Counter()
    for y in centers:
        if y % 3 == 0:
            continue
        counts, _, _ = coefficients(series, y)
        for stride in (2, 4, 8):
            for low in range(stride):
                slots = [(u-low)//stride for u, n in counts.items()
                         if n % 2 and u % stride == low]
                assert all(-32 <= i < 32 for i in slots)
                m = len(slots)
                if m <= 12 and unique_pairs(slots):
                    assert (rank(matrix(slots)) <= 3) == (m <= 3)
                    stats["rank test"] += 1
                for mask in range(64):
                    if mask.bit_count() > 2:
                        continue
                    key = stride*mask+stride-1
                    lifted = sum(n for u, n in counts.items()
                                 if (u+stride-1-low) & key == key)
                    assert lifted % 2 == sum(i & mask == mask for i in slots) % 2
                    stats["coefficients"] += 1
                stats["sections"] += 1
    print("Centers and sections", centers, dict(stats))


if __name__ == "__main__":
    costs()
    check_branch()
    local((7, 17, 23))
    local((31, 41, 47))
    binary = Field(28)
    random = Random(240212)
    ambiguity(binary, random)
    planted(binary, random)
    small_series = factor(63)
    sections(small_series, range(2, 65, 2))
    sections(small_series, range(66, 129, 2))
