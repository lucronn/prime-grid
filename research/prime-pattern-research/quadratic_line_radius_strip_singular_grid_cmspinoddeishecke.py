"""Normalized quaternion maps for the reflected signed Eisenstein query."""

from collections import Counter
from math import isqrt

from quadratic_line_radius_strip_singular_grid_cmspinoddeisdouble import direct, label, orient, triple
from quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein import coefficients, factor


def matrices(prime):
    bound = isqrt(prime)
    for u in range(bound+1):
        for v in range(-bound, bound+1):
            if (u+v) % 2 == 0 or (u == 0 and v < 0):
                continue
            for z in range(-bound, bound+1):
                n = prime-u*u-3*v*v-3*z*z
                if n < 0 or isqrt(n)**2 != n:
                    continue
                for w in sorted({isqrt(n), -isqrt(n)}):
                    assert (w+z) % 2 == 0
                    c, d = u*u-3*v*v, -2*u*v
                    e, f = w*w-3*z*z, 2*w*z
                    g, h = u*w+3*v*z, u*z-v*w
                    i, j = u*w-3*v*z, u*z+v*w
                    matrix = ((c-e, -3*(d+f), -2*g),
                              (d-f, c+e, -2*h),
                              (2*i, 6*j, u*u+3*v*v-w*w-3*z*z))
                    yield (u, v, w, z), matrix


def product(u, v, a, b):
    # (u+v sqrt(-3))(a+b omega) in the basis 1, omega.
    return (u+v)*a-2*v*b, 2*v*a+(u-v)*b


def move(quaternion, row):
    u, v, w, z = quaternion
    a, b, c, d = row
    i, j = product(u, v, a, b)
    k, l = product(w, -z, c, d)
    m, n = product(w, z, a, b)
    s, t = product(u, -v, c, d)
    return orient(i-k, j-l, m+s, n+t)


def apply(matrix, row):
    p, q, r = row
    return tuple(a*p+b*q+c*r for a, b, c in matrix)


def line(matrix, prime):
    lines = set()
    for column in zip(*matrix):
        leading = next((a for a in column if a % prime), None)
        if leading is not None:
            lines.add(tuple(a*pow(leading, -1, prime) % prime for a in column))
    assert len(lines) == 1
    p, q, r = lines.pop()
    assert (p*p+3*q*q+r*r) % prime == 0
    return p, q, r


def output(matrix):
    return tuple(label(*col) for col in zip(*matrix))


def scaled(prime):
    return prime if prime % 4 == 1 else -prime


def check_maps(prime, maps):
    assert len(maps) == prime+1
    assert len({line(matrix, prime) for _, matrix in maps}) == prime+1
    rows = Counter(output(matrix) for _, matrix in maps)
    for a, b, c in rows:
        assert (a % 4, b % 4, c % 4) == (3, 1, 2)
        assert b % 3 == 0 and a*a + b*b//3 + c*c == 8*prime*prime
    if prime % 8 in (1, 7):
        special = scaled(prime)
        assert rows[-special, -3*special, 2*special] == (2 if prime % 3 == 1 else 0)
        assert all(n == 1 for k, n in rows.items() if k[0] % prime)
    if prime == 7:
        for quat, matrix in maps:
            print("Seven", quat, output(matrix))


def kappa(prime, y, v):
    p, q, r = v
    x = label(*v)
    if (2*y*y-x*x) % prime:
        return 0
    return 1 + ((p-q) % prime == (2*p+r) % prime == 0)


def transfer(prime, y, maps, shells, series, stats):
    target = prime*y
    source = shells[y]
    actual = Counter()
    common = Counter()
    common_x = Counter()
    expected_x = Counter()
    expected = Counter()
    for row in source:
        v = triple(*row)
        if prime % 3 == 1:
            expected[tuple(scaled(prime)*n for n in v)] += 2
            if prime % 8 in (1, 7):
                overlap = kappa(prime, y, v)
                expected_x[scaled(prime)*label(*v)] += 4-overlap
                stats[f"overlap {overlap}"] += 1
        for quat, matrix in maps:
            pair = move(quat, row)
            out = apply(matrix, v)
            assert triple(*pair) == out
            x = label(*out)
            assert x % 4 == 1
            actual[pair] += 1
            if not any(n % prime for n in out):
                common[out] += 1
            if x % prime == 0:
                common_x[x] += 1
    target_counts = Counter(shells[target])
    if y % prime == 0:
        assert actual != target_counts
        missing = Counter({orient(*(prime*a for a in row)): prime for row in shells[y//prime]})
        assert actual == target_counts + missing
        stats["repeats"] += 1
        return
    assert actual == target_counts
    assert common == expected
    if prime % 8 in (1, 7):
        assert common_x == expected_x
        stats["common vector"] += common.total()
        stats["common address"] += common_x.total()
    shifted = Counter((label(*triple(*row))-1)//4 for row in actual)
    assert shifted == coefficients(series, target)[0]
    stats["centers"] += 1
    stats["integer outputs"] += actual.total()


def seven_expansion(p, q, r):
    x = label(p, q, r)
    offset = 12*(p-q)
    return [-7*x, -7*x] + [base + delta for base in (5*x, 12*r-7*x, 12*r+x)
                          for delta in (-offset, offset)]


def fold(values, modulus, strike=False):
    result = set()
    for value in values:
        if not strike or value % 7:
            result.symmetric_difference_update((value % modulus,))
    return result


def low_transfer(maps):
    rows = [output(matrix) for _, matrix in maps]
    checked = 0
    for p in range(0, 32, 2):
        for q in range(1, 32, 2):
            for r in range(1, 32, 2):
                x = label(p, q, r)
                if x % 4 != 1:
                    continue
                direct_values = [a*p + b*q + c*r for a, b, c in rows]
                assert sorted(direct_values) == sorted(seven_expansion(p, q, r))
                assert fold(direct_values, 32) == {(x+8) % 32, (x+16) % 32}
                checked += 1
    print("All seven residue triples", checked)


def collision(shells, maps):
    for y in sorted(shells):
        if y % 7:
            by_input = {}
            for source in sorted({triple(*row) for row in shells[y]}):
                x = label(*source)
                outputs = [label(*apply(matrix, source)) for _, matrix in maps]
                assert sorted(outputs) == sorted(seven_expansion(*source))
                primitive = [t for t in outputs if t % 7]
                parity = {z for z, n in Counter(primitive).items() if n % 2}
                if x in by_input:
                    previous, other, earlier = by_input[x]
                    if earlier != parity and Counter(outputs) != Counter(other):
                        assert fold(other, 64) != fold(outputs, 64)
                        assert fold(other, 32, True) != fold(outputs, 32, True)
                        print("Collision, center and x", y, x)
                        print("First input and outputs", previous, other)
                        print("Second input and outputs", source, outputs)
                        print("Modulo 64", sorted(fold(other, 64)), sorted(fold(outputs, 64)))
                        print("Struck mod 32", sorted(fold(other, 32, True)), sorted(fold(outputs, 32, True)))
                        return
                by_input[x] = source, outputs, parity
    raise AssertionError("missing paired-input control")


if __name__ == "__main__":
    shells = direct(512)
    series = factor(255)
    for primes in ((7, 5, 11, 13), (17, 19, 23, 31, 41, 47, 73)):
        stats = Counter()
        for prime in primes:
            maps = list(matrices(prime))
            check_maps(prime, maps)
            if prime == 7:
                low_transfer(maps)
                collision(shells, maps)
            for y in range(4, 512//prime+1, 4):
                if y % 3:
                    transfer(prime, y, maps, shells, series, stats)
        print("Primes and comparisons", primes, dict(stats))
