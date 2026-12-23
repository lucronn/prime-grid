"""Unit orbits in the Hilbert theta factors and their signed address sections."""

from collections import Counter
from math import gcd, isqrt

from quadratic_line_radius_strip_singular_grid_cmspinoddmass import character, representations
from quadratic_line_radius_strip_singular_grid_cmspintail import divisors


def pell(j):
    a, b = 1, 0
    for _ in range(abs(j)):
        a, b = 3*a+4*b, 2*a+3*b
    return a, b if j >= 0 else -b


def apply(unit, q, x):
    a, b = unit
    return a*q+4*b*x, (b//2)*q+a*x


def reduce_term(q, x):
    while 4*abs(x) > q:
        q, x = apply((3, -2 if x > 0 else 2), q, x)
    assert 4*abs(x) < q
    return q, x


def fundamental(limit):
    terms = set()
    for a in range(1, isqrt(limit)+1, 2):
        bound = isqrt((limit-a*a)//2)
        for c in range(-bound, bound+1):
            q, x = a*a+2*c*c, a*c
            u, v = a+2*c, a+c
            assert apply((3, 2), q, x) == (u*u+2*v*v, u*v)
            assert reduce_term(q, x) == reduce_term(u*u+2*v*v, u*v)
            if 4*abs(x) < q:
                terms.add((q, x))
    return terms


def folded(limit):
    terms = fundamental(limit)
    full, central, adjacent = Counter(), Counter(), Counter()
    bound = (4*((limit-1).bit_length())+3)//5
    for j in range(-bound, bound+1):
        unit = pell(j)
        for q, x in terms:
            if 5*q > limit:
                continue
            v, w = apply(unit, q, x)
            for n, z in terms:
                if (n+5*v) % 8:
                    continue
                key = reduce_term(n+5*v, z+5*w)
                if key[0] <= limit:
                    full[key] += 1
                    if j == 0:
                        central[key] += 1
                    if abs(j) <= 1:
                        adjacent[key] += 1
    return full, central, adjacent


def check(data, lower, upper):
    counts = Counter()
    for y in range(lower, upper+1, 2):
        if y % 5 == 0:
            continue
        radius = isqrt(2*y*y)
        grouped = {}
        shifted = set()
        for x in range(1-4*((radius+1)//4), radius+1, 4):
            n = 2*y*y-x*x
            expected = sum(character(-5, d, False)*representations(n//(d*d), 2)
                           for d in divisors(gcd(y, x)))
            q, z = reduce_term(4*y, x)
            assert q*q-8*z*z == 8*n
            if q < 4*y:
                assert q not in shifted
                shifted.add(q)
            values = tuple(table[q, z] for table in data)
            assert expected == values[0]
            grouped[x] = expected, *values
            counts["labels"] += 1
            counts["shifted"] += q != 4*y
            counts["negative"] += x < 0
        for k in (3, 5, 7, 9):
            for b in range(1, 1 << k, 4):
                members = [values for x, values in grouped.items() if (x-b) % (1 << k) == 0]
                totals = [sum(values[j] for values in members) for j in range(4)]
                assert totals[0] == totals[1]
                counts["bins"] += 1
                counts["central errors"] += (totals[0] ^ totals[2]) & 1
                counts["adjacent errors"] += (totals[0] ^ totals[3]) & 1
    assert counts["central errors"] and counts["adjacent errors"]
    print("Centers", lower, upper, dict(counts))


def dyadic():
    checks = 0
    for j in range(1, 129):
        a, b = pell(j)
        assert b & -b == 2*(j & -j)
        for y in (2, 4, 10, 32):
            for x in (-7, -3, 1, 5):
                delta = (a-1)*y+b*x
                assert delta & -delta == b & -b
                new_x = 2*b*y+a*x
                assert (new_x-x) % (b & -b) == 0
                checks += 1
    print("Dyadic checks", checks)


def schedule():
    k = 166490646
    edges = [pell(j) for j in range(6)]
    assert pell(6)[0]-pell(6)[1] > 4096
    for lag in (20, 21, 22):
        bits = k-lag-1
        height = 1 << (lag+2)
        endpoint = isqrt(2*height*height)
        stride = pow(2, bits, 5)
        assert height*stride % 5 in (2, 3)

        def selected(n):
            return 1+2*sum((n+5-r)//5 for r in range(1, 6) if stride*r % 5 in (0, 1, 4))

        cutoffs = []
        for a, b in edges:
            numerator, denominator = a+2*b, a+b
            assert denominator*height*4 < 1 << 60
            if denominator > 1:
                assert numerator*height % denominator
            cutoffs.append(min(endpoint, numerator*height//denominator))
        assert cutoffs[-1] == endpoint
        counts = [selected(cutoffs[0])]
        counts += [selected(right)-selected(left) for left, right in zip(cutoffs, cutoffs[1:])]
        assert sum(counts) == {20: 7117969, 21: 14235939, 22: 28471879}[lag]
        print("Lag, bits, sectors, distinct reduced first exponents",
              lag, bits, counts, 1+sum(counts[1:]))


if __name__ == "__main__":
    pilot = folded(512)
    check(pilot, 2, 64)
    check(pilot, 66, 128)
    dyadic()
    schedule()
