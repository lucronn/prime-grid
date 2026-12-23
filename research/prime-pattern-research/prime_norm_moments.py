"""Test universal parent-to-child transfer and signed norm subcollections."""

from collections import Counter, defaultdict
from itertools import product
from math import comb, factorial, gcd

import numpy as np

from prime_scalar_bins import proper_terms
from prime_scalar_intervals import norm_mask


def newton_test():
    stats = Counter()
    for bits in (1, 2, 3, 5, 8, 12, 21, 61):
        for h in range(1, 6 if bits < 61 else 4):
            width = 1 << h
            degree = width-1+(bits-1)*(width//2)
            stop = 2*degree+9
            mask = np.uint64((1 << bits)-1)
            # Rows are free coordinates and columns are the disjoint residue indicators.
            values = np.zeros((stop, width), dtype=np.uint64)
            xs = np.arange(stop)
            values[xs, xs % width] = 1
            diffs = values.copy()
            coefficients = np.empty_like(values)
            for k in range(stop):
                coefficients[k] = diffs[0] & mask
                diffs = np.diff(diffs, axis=0)
            assert np.all(coefficients[degree] == 1 << (bits-1))
            assert not coefficients[degree+1:].any()
            # In the Newton series, multiplying by (1+T)^width - T^width
            # should give T^r(1+T)^(width-1-r) in column r.
            numerator = coefficients.copy()
            for k in range(1, width):
                numerator[k:] += np.uint64(comb(width, k))*coefficients[:-k]
            numerator &= mask
            expected = np.zeros_like(numerator)
            for r in range(width):
                for k in range(r, width):
                    expected[k, r] = comb(width-1-r, k-r) % (1 << bits)
            assert np.array_equal(numerator, expected)
            assert not np.array_equal(coefficients[degree], np.zeros(width))
            if width == 2:
                for k in range(1, bits+1):
                    assert int(coefficients[k, 1]) == (-2)**(k-1) % (1 << bits)
            stats["masks"] += width
            stats["coefficient checks"] += width*stop
            stats["degree failures"] += width
    print("Newton series", dict(stats))


def descendants():
    stats = Counter()
    for bits, j, digit in product((1, 2, 3, 5, 8, 12, 21, 61), range(9), range(2)):
        modulus = 1 << bits
        length = 2*(2*j+1+bits)+9
        differences = [comb(n//2, j) % modulus if n % 2 == digit else 0
                       for n in range(length)]
        for k in range(length):
            def coefficient(power):
                t = k-power
                return (-2)**t*comb(j+t, t) if t >= 0 else 0

            predicted = coefficient(2*j+1)
            if digit == 0:
                predicted += coefficient(2*j)
            assert differences[0] == predicted % modulus
            stats["child coefficients"] += 1
            differences = [(b-a) % modulus for a, b in zip(differences, differences[1:])]
        stats["child moment series"] += 1
    print("child moments", dict(stats))


def signed_point(b, signs, modulus):
    x, y = 1, 3
    for j, sign in enumerate(signs, 1):
        base = 1 << (b+10+3*j)
        u = base+(1-base) % modulus
        change = sign << b
        x, y = x*u-3*y*(change//2), y*u+2*x*change
    assert x > 0 and y > 0 and x % 2 == y % 2 == 1
    assert x % 3
    return x, y


def cube_control():
    stats = Counter()
    for b, length, modulus in product((5, 21, 39, 64), range(1, 7), (6, 48)):
        choices = list(product((1, -1), repeat=length))
        points = [signed_point(b, signs, modulus) for signs in choices]
        assert len(set(points)) == 1 << length
        assert len({4*x*x+3*y*y for x, y in points}) == 1
        if modulus == 48:
            assert all(y % 16 in (3, 13) for x, y in points)
        else:
            stats["weak y-class violations"] += sum(y % 16 not in (3, 13) for x, y in points)
        es = [(x*x-1)//24 for x, _ in points]
        assert len({x % (1 << b) for x, y in points}) == 1
        assert len({e % (1 << (b-2)) for e in es}) == 1
        normalized = [(x >> b, e >> (b-2), (-1)**signs.count(-1))
                      for signs, (x, y), e in zip(choices, points, es)]
        for side in (0, 1):
            offsets = {row[2]*(-1)**(row[side] % 2) for row in normalized}
            assert len(offsets) == 1
        for degree in range(length):
            for left in range(degree+1):
                right = degree-left
                raw = sum(sign*z**left*w**right for z, w, sign in normalized)
                assert raw % (1 << (b*(length-degree))) == 0
                integer_valued = sum(sign*comb(z, left)*comb(w, right) for z, w, sign in normalized)
                denom = factorial(left)*factorial(right)
                assert integer_valued*denom % (1 << (b*(length-degree))) == 0
                stats["ordinary and binomial comparisons"] += 1
        stats["cubes"] += 1
        stats["points"] += len(points)
    assert 5**32*2**32 < factorial(32)
    assert 21*2433 < 52000
    assert 166096420-55025892-55535036 == 55535036+456
    print("signed control", dict(stats))


def original_counts():
    stats = Counter()
    seen = {}
    for b in range(2, 13):
        size = 1 << b
        step = 96*35*size
        for r in range(1, size, 4):
            reflected = pow(r, -1, size)
            assert (r == reflected) == (r in (1, 1+size//2))
            images = [pow(r+side*size, -1, 2*size) for side in (0, 1)]
            assert {v % size for v in images} == {reflected}
            if r == 1:
                assert images == [1, 1+size]
            elif r == 1+size//2:
                assert images == [r+size, r]
            stats["keys"] += 1
        for c in range(1, 41):
            anchor = 64*size*c-1
            if anchor % 96 != 31 or gcd(anchor, 35) != 1:
                continue
            groups = defaultdict(list)
            word = 127
            for n, v, i in proper_terms(anchor, step, 7):
                assert (step-v) % (2*size) == pow(n, -1, 2*size)
                assert 9*(i+step-n-v) > step
                groups[n % size].append((n//size, i))
                word ^= 1 << i
                stats["proper terms"] += 1
            assert word == norm_mask(anchor, step, 7)
            stats["rows"] += 1
            for r, group in groups.items():
                parent = len(group) % 8, sum(i for u, i in group) % 8
                subset = [i for u, i in group if u % 2]
                child = len(subset) % 8, sum(subset) % 8
                for q in (0, 1):
                    recovered = sum((-2)**(j-1)*comb(u, j)*i**q
                                    for u, i in group for j in range(1, 4))
                    assert recovered % 8 == child[q]
                stats["different child"] += seen.setdefault((b, r, parent), child) != child
                stats["occupied keys"] += 1
    print("original counts", dict(stats))
    assert stats["different child"]


if __name__ == "__main__":
    newton_test()
    descendants()
    cube_control()
    original_counts()
