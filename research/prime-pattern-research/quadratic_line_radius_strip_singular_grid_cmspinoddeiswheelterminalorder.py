"""Low-norm fibers, rational lifts and finite checks of recurrence orders."""

from collections import Counter
from math import gcd, isqrt

from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlycarry import binary_rank, field_rank, mul
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalslope import canonical, solve
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalfib import basis_rows, direct


def powers_through(t):
    return [1 << j for j in range(2, t.bit_length())]


def check_counts():
    stats = Counter()
    for t in (64, 128, 256):
        for d in (16, 32, 64):
            pairs = [(r, z) for r in range(1, t, 2) for z in range(1, t, 2)
                     if (r*r+6*z*z) % (2*d) == d-1]
            for q in powers_through(t):
                fibers = Counter()
                one_sign = Counter()
                for r, z in pairs:
                    a = r*pow(z, -1, q) % q
                    slope = canonical(a, q)
                    fibers[slope] += 1
                    one_sign[slope] += a == slope
                    # The unshifted -1 class agrees below D and fails at D.
                    wrong = (slope*slope+6)*z*z % (2*min(q, d))
                    stats["wrong -1"] += wrong != 2*min(q, d)-1
                    assert wrong == (d-1) % (2*min(q, d))
                assert len(fibers) == q//4
                for a, value in fibers.items():
                    assert value*q*d == 4*t*t and one_sign[a]*2 == value
                    stats["fibers"] += 1
                    stats["omitted sign"] += value-one_sign[a]
                stats["pair visits"] += len(pairs)
    print("Counts", dict(stats))


def check_lifts():
    stats = Counter()
    for h in (2, 3, 8, 16, 32, 64):
        bound = 6*h+3
        lifts = []
        for s in range(1, isqrt(bound)+1, 2):
            for t in range(1, isqrt(bound//6)+1, 2):
                length = (s*s+6*t*t)//gcd(s, 3)
                if gcd(s, t) == 1 and (length-1)//2 <= h:
                    lifts.append((s, t))
        for q in powers_through(256):
            slopes = {canonical(s*pow(t, -1, q), q) for s, t in lifts}
            assert len(slopes) <= len(lifts) <= bound
            if q*q*6 > bound*bound:
                assert len(slopes) == len(lifts)
            stats["unions"] += 1
            stats["collisions"] += len(lifts)-len(slopes)
        print("Order cap", h, "rational lifts", len(lifts), "at 256", len(slopes))
    print("Lifts", dict(stats))


def check_shared():
    # Multiplication by lambda permutes all paired nonzero classes, even nonunits.
    length = 55
    values = [7, pow(3, -1, length)]
    delta = values[0]*pow(values[1], -1, length) % length
    assert delta*delta % length == 1
    expected = (gcd(length, delta-1)-1)*(gcd(length, delta+1)-1)//4
    rows = []
    for i in range(1, (length+1)//2):
        first, second = (canonical(i*v, length) for v in values)
        rows.append((1 << first) ^ (1 << second))
    assert binary_rank(rows) == expected
    print("Shared degree", (length-1)//2, "fixed", rows.count(0), "binary sum", expected)


def evaluate(poly, point, degree):
    result = 0
    for i in reversed(range(poly.bit_length())):
        result = mul(result, point, degree) ^ ((poly >> i) & 1)
    return result


def specialize(seq, size, point, degree):
    values = [evaluate(v, point, degree) for v in seq]
    rows = []
    for i in range(size):
        row = values[i:i+size]
        for _ in range(2*(size-1-i)):
            row = [mul(v, v, degree) for v in row]
        rows.append(row)
    return field_rank(rows, degree)


def check_ranks():
    basis = basis_rows()
    one, three, combined = [], [], []
    for p in (4, 8, 16, 32, 64, 128, 256):
        def read(s, t=1):
            a = s*pow(t, -1, p) % p
            return solve(direct(p, a), (p*p-16)//48, basis)
        one.append(read(1))
        three.append(read(3))
        combined.append(read(7) ^ read(1, 3))
    for name, seq, size in (("one", one, 4), ("three", three, 2),
                            ("difference", [a ^ b for a, b in zip(one, one[1:])], 3),
                            ("shared prefix", combined, 4)):
        ranks = Counter()
        for degree, points in ((7, range(8)), (31, range(2, 6))):
            for point in points:
                ranks[specialize(seq, size, point, degree)] += 1
        assert max(ranks) <= size
        if name != "shared prefix":
            assert max(ranks) == size
        print(name, "specialized ranks", dict(ranks))


def mixed_tests():
    # Exact polynomials from the independently checked rules. Use a longer
    # tail than the initial square to detect a spurious increase in rank.
    one, three = [1], [1, 2]
    delta = [2, (1 << 2) ^ (1 << 5), sum(1 << i for i in (9, 10, 18, 21))]
    # Evaluate first, so powers are always reduced in the chosen field.
    ranks = Counter()
    for degree, points in ((7, range(8)), (31, range(2, 6))):
        for point in points:
            def times_power(poly, exponent):
                power = point
                while exponent:
                    if exponent % 2:
                        poly = mul(poly, power, degree)
                    power = mul(power, power, degree)
                    exponent //= 2
                return poly
            a = [evaluate(v, point, degree) for v in one]
            b = [evaluate(v, point, degree) for v in three]
            diff = [evaluate(v, point, degree) for v in delta]
            for j in range(12):
                step = 4 << (2*j)
                b.append(times_power(b[j] ^ b[j+1], step))
                diff.append(times_power(diff[j], 9*step) ^ times_power(diff[j+1], 12*step)
                            ^ times_power(diff[j+2], 8*step) ^ times_power(diff[j+2], 16*step))
                a.append(a[-1] ^ diff[j])
            for label, seq, order in (
                ("raw mix", [a[i] ^ b[i] for i in range(13)], 6),
                ("shifted mix", [diff[i] ^ b[i+1] for i in range(13)], 5),
            ):
                rows = []
                for i in range(7):
                    row = seq[i:i+7]
                    for _ in range(2*(6-i)):
                        row = [mul(v, v, degree) for v in row]
                    rows.append(row)
                rank = field_rank(rows, degree)
                assert rank <= order
                ranks[label, rank] += 1
    assert ranks["raw mix", 6] and ranks["shifted mix", 5]
    print("Mixed", dict(ranks))


def unit_blocks():
    groups = {}
    for s in range(1, 40, 2):
        for t in range(1, 18, 2):
            if gcd(s, t) != 1:
                continue
            g = gcd(s, 3)
            length = (s*s+6*t*t)//g
            if length <= 511:
                groups.setdefault(length, []).append(s//g*pow(t, -1, length) % length)
    stats = Counter()
    for length, labels in groups.items():
        units = [a for a in range(1, length//2+1) if gcd(a, length) == 1]
        for mask in range(1, 1 << len(labels)):
            chosen = [v for j, v in enumerate(labels) if (mask >> j) & 1]
            rows = [sum(1 << canonical(a*v, length) for v in chosen) for a in units]
            assert all(row.bit_count() == len(chosen) for row in rows)
            rank = binary_rank(rows)
            assert rank*len(chosen) >= len(units)
            assert 5*rank*rank >= 4*length
            stats["blocks"] += 1
            stats["mixed"] += len(chosen) > 1
            stats["tight"] += rank*len(chosen) == len(units)
    print("Unit blocks", len(groups), dict(stats))


if __name__ == "__main__":
    check_counts()
    check_lifts()
    check_shared()
    check_ranks()
    mixed_tests()
    unit_blocks()
