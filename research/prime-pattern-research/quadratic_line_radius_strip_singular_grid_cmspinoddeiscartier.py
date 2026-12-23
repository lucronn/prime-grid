"""Cartier translation, wrap terms and actual low bits of the endpoint shifts."""

from collections import Counter, defaultdict
from itertools import product
from math import comb

from quadratic_line_radius_strip_singular_grid_cmspinoddeispure import Field, ORDER, binary_terms, certified_rows, powers, starts


def root_law(k, d, s):
    modulus, stride = 1 << d, 1 << (k-s)
    root = {x*x % (2*modulus): x for x in range(1, modulus, 4)}
    assert len(root) == modulus//4
    distribution = defaultdict(Counter)
    for y in range(2, modulus, 2):
        h = (y & -y).bit_length()-1
        if 2*h+3 > d:
            continue
        low = root[(1+2*y*y-modulus) % (2*modulus)]
        for x in range(low, stride, modulus):
            distribution[h][(1-x) % stride] += 1
    for h, counts in distribution.items():
        power = 1 << (2*h+3)
        assert len(counts) == stride//power
        assert len({i % power for i in counts}) == 1
        assert len(set(counts.values())) == 1
    print("Width, valuation, support and repetitions", k,
          [(h, len(row), max(row.values())) for h, row in distribution.items()])


def subsets(n):
    part = n
    while True:
        yield part
        if not part:
            break
        part = (part-1) & n


def monomials():
    count = 0
    for top in (8, 16, 32, 64):
        stride = top//4
        for i, j in product(range(top), repeat=2):
            for r in (stride-1, top+stride-1):
                left = sum(0 <= r-k <= j and (r-k) & j == r-k for k in subsets(i))
                assert left % 2 == comb(i+j, r) % 2
                count += 1
    print("Vandermonde checks", count)


def endpoints():
    targets = set()
    for base, start in starts(7, 4, 3, 1, ()):
        rows = certified_rows(128, 16, 2, base, start, 256)
        for j, row in enumerate(rows):
            line = 256*(base+48*j)+start-2
            pieces = sorted(row)
            if len(pieces) == 2 and pieces[0][1] == pieces[1][0]:
                lo, hi = pieces[0][0], pieces[1][1]
                targets.update(line+16*i for i in (lo, lo+8, hi))
                continue
            for lo, hi in pieces:
                shift = -8 if lo < 0 else 0
                targets.update(line+16*(i+shift) for i in (lo, hi))
    return targets


def translated(series, shift, power):
    by_degree = defaultdict(Counter)
    for e in series:
        high, low = divmod(e+shift, 128)
        for r in subsets(low):
            by_degree[high][r] ^= power[low-r]
    return by_degree


def coefficient_check():
    field = Field(56)
    a = field.generator(ORDER)
    b = field.power(a, 1 << 52)
    assert field.power(b, 16) == a
    power = powers(field, b, 256)
    inverse = powers(field, field.inverse(b), 256)
    targets = endpoints()
    upper = max(targets)+256
    raw, _ = binary_terms(256, 1, 2*upper+1)
    first = [e//2 for e, count in raw.items() if count % 2]
    second = [3*e for e in first if 3*e < upper]
    series = Counter(i+j for i in first for j in second if i+j < upper)
    support = [e for e, count in series.items() if count % 2]
    right = translated(second, 0, power)
    stats = Counter()
    for h in sorted(targets):
        m, rem = divmod(h+112, 128)
        shift = 127-rem
        expected = 0
        for gap in range(0, 128, 16):
            if series[h+gap] % 2:
                expected ^= power[gap]
        whole, wrong = 0, 0
        for e in support:
            quotient, residue = divmod(e+shift, 128)
            if quotient == m and residue % 16 == 15:
                whole ^= power[residue-15]
                wrong ^= inverse[residue-15]
        assert whole == expected
        left = translated(first, shift, power)
        plain, high, constant = 0, 0, 0
        for rank, piece in left.items():
            at = right.get(m-rank, {})
            previous = right.get(m-rank-1, {})
            for i, weight in piece.items():
                if i <= 15:
                    plain ^= field.mul(weight, at.get(15-i, 0))
                else:
                    high ^= field.mul(weight, previous.get(143-i, 0))
                    constant ^= field.mul(weight, at.get(143-i, 0))
        correction = field.mul(constant, power[128])
        assert plain ^ high ^ correction == expected
        stats["endpoints"] += 1
        stats["nonzero"] += bool(expected)
        stats["no carry"] += plain != expected
        stats["no high"] += bool(high)
        stats["no constant"] += bool(correction)
        stats["inverse"] += wrong != expected
    assert stats["no carry"] and stats["inverse"]
    print("Endpoint contractions", dict(stats))


def production():
    k = 166_490_646
    low = k-16-515
    assert low == 166_490_115
    assert 2*(low//2-83_000_001)**2 > low*1_000*694//1000
    assert 2*(42_000_000-515-(low+3)//4)**2 > low*2_000*694//1000
    assert 1039+(1039+1039**2)//(1 << 744)+1 < 2**11
    print("Independent bits per shift, lower weight, upper overlap", low, 83_000_001, 42_000_000)


if __name__ == "__main__":
    root_law(12, 8, 3)
    root_law(16, 11, 4)
    monomials()
    coefficient_check()
    production()
