"""Euler rotations, explicit binary products and finite shared coefficients."""

from collections import Counter
from math import isqrt

from quadratic_line_radius_bilateral import address
from quadratic_line_radius_euler_sources import bilateral, mult, pentagonal_power, section
from smooth import row_rank


def quadratic(i, offset):
    return 8*i*i+offset*i


def balanced(i, m):
    return (i+m//2) % m-m//2


def polynomial_checks():
    limit = 8192
    euler = pentagonal_power(51, 2*limit)
    expected = section(euler, 2)
    factors = [bilateral(limit, 8, i) for i in (3, 5)]
    rotated = mult(*factors, limit)
    assert rotated == expected
    mask = (1 << (limit+1))-1
    direct = 1
    for j in range(1, limit+1):
        if j % 8 in (3, 5) or not j % 32:
            direct ^= (direct << j) & mask
    assert direct == rotated
    wrong = mult(*[sum(1 << quadratic(j, c) for j in range(isqrt(limit)+1)
                        if quadratic(j, c) <= limit) for c in (3, 5)], limit)
    assert wrong != rotated
    print("Gaussian coefficients, wrong without negative indices",
          limit+1, (wrong ^ rotated).bit_count())


def lift_pairs(bits, residue):
    pairs = [(0, 0)]
    for j in range(bits):
        step = 2**j
        result = []
        for x, y in pairs:
            carry = (quadratic(x, 3)+quadratic(y, 5)-residue)//step
            for left in (0, 1):
                right = (carry+left) % 2
                result.append((x+step*left, y+step*right))
        pairs = result
    return pairs


def sections():
    stats = Counter()
    for bits in range(8):
        m = 2**bits
        # A normalized factor has just the leading one and at most one
        # further nonzero term below 8m. Use full bilateral sums to check.
        limit = 8*m-1
        upper = m*(limit+1)-1
        full = mult(bilateral(upper, 8, 3), bilateral(upper, 8, 5), upper)
        inverse = {quadratic(j, 5) % m: j for j in range(m)}
        assert len(inverse) == m and len({quadratic(j, 3) % m for j in range(m)}) == m
        for residue in sorted({0, m-1, (5*m//8-1) % m}):
            pairs = lift_pairs(bits, residue)
            expected = [(i, inverse[(residue-quadratic(i, 3)) % m]) for i in range(m)]
            assert sorted(pairs) == expected
            combined = shifted_wrong = 0
            basis = []
            for i, j in pairs:
                a, b = balanced(i, m), balanced(j, m)
                start = (quadratic(a, 3)+quadratic(b, 5)-residue)//m
                left, right = 16*a+3, 16*b+5
                assert 0 < abs(left) < 8*m and 0 < abs(right) < 8*m
                value = mult(bilateral(limit, 8*m, left), bilateral(limit, 8*m, right), limit)
                least = 8*m-max(abs(left), abs(right))
                assert (value-1) % (2**(least+1)) == 2**least
                basis.append(value)
                combined ^= value << start
                shifted_wrong ^= value
            mask = (1 << (limit+1))-1
            actual = section(full, m, residue)
            assert combined & mask == actual
            assert row_rank(basis) == m
            stats["sections"] += 1
            stats["normalized products"] += m
            stats["coefficient comparisons"] += limit+1
            stats["wrong without carries"] += shifted_wrong != actual
    assert stats["wrong without carries"]
    print("Section checks", dict(stats))


def reference(x, form):
    """Build every required address by matching positive square residues."""
    first = 1+5*x
    store = {i*i % (8*x): i*i for i in range(1, x, 2)}
    assert len(store) == x//2
    values = bytearray(x//8)
    for y in range(1, isqrt((x*x-1)//form)+1, 2):
        other = form*y*y
        left = store.get((first-other) % (8*x))
        if left is not None and left+other < x*x:
            values[(left+other-first)//(8*x)] ^= 1
    return values


def root(value, modulus):
    """The unique positive root below modulus/4 when value is 1 mod 8."""
    assert value % 8 == 1 and modulus >= 8
    r, power = 1, 8
    while power < modulus:
        if (r*r-value) % (power*2):
            r += power//2
        power *= 2
    r = min(r, modulus//2-r)
    assert 0 < r < modulus//4 and (r*r-value) % modulus == 0
    return r


def high_words(x, form, stats):
    first = 1+5*x
    period = 4*form
    sign = 25 if form == 16 else 11
    modulus = 8*x//form
    values = bytearray(x//8)
    short = bytearray(x//8)
    for start in (sign, period-sign):
        for i in range(start, x, period):
            delta = first-i*i
            assert delta % (8*form) == form
            y = root(delta//form, modulus)
            stats["roots"] += 1
            addresses = []
            for index, j in enumerate((y, modulus//2-y)):
                excess = i*i+form*j*j-first
                assert excess % (8*x) == 0 and excess >= 0
                k = excess//(8*x)
                addresses.append(k)
                if k >= len(values):
                    continue
                stats["terms"] += 1
                stats["cancellations"] += values[k]
                values[k] ^= 1
                if index == 0:
                    short[k] ^= 1
            assert addresses[1]-addresses[0] == modulus//4-y
    assert values == reference(x, form)
    stats["window"] += len(values)
    stats["occupied"] += sum(values)
    stats["wrong with one root"] += sum(v != w for v, w in zip(values, short))
    return values


def compare_windows():
    totals = {form: Counter() for form in (8, 16)}
    checks = Counter()
    for a in range(7, 18, 2):
        x = 1 << a
        left, right = [high_words(x, form, totals[form]) for form in (8, 16)]
        checks["off-target differences"] += sum(v != w for v, w in zip(left, right))
        for u in (1, 3, 5, 7, 9, 11, 21, 35):
            slopes = range(1, isqrt(x-2)//u+1, 2)
            if not slopes:
                continue
            indices = [(x-7-(u*t)**2)//8 for t in slopes]
            assert all(left[i] == right[i] for i in indices)
            checks["labels"] += len(indices)
            checks["batches"] += 1
            for d in range((len(slopes)-1).bit_length()+1):
                groups = {}
                for i, t in zip(indices, slopes):
                    pair = groups.setdefault(address(t) % (2**d), [0, 0])
                    pair[0] ^= left[i]
                    pair[1] ^= right[i]
                assert all(v == w for v, w in groups.values())
                checks["queries"] += len(groups)
                checks["odd answers"] += sum(v for v, _ in groups.values())
    assert checks["off-target differences"] and checks["odd answers"]
    for form in totals:
        assert totals[form]["wrong with one root"]
        print("Lifted form", form, dict(totals[form]))
    print("Actual slope comparisons", dict(checks))


if __name__ == "__main__":
    polynomial_checks()
    sections()
    compare_windows()
