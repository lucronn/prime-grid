"""Evaluate the dense theta query by two small equations per low-coordinate row."""

from collections import Counter
from itertools import product
from math import gcd, isqrt, prod

from flint import ctx, fmpz, fmpz_mat, fmpz_mpoly_ctx, fmpz_poly

POLYS = fmpz_mpoly_ctx.get(("u", "v"))
MONOMIALS = ((0, 0), (0, 1), (0, 2), (1, 1), (2, 0), (1, 0))
WIDTH = 1 << 27
EXPONENT = 332_192_812


def norm(u, v):
    return 5 * (4 * u + 1) ** 2 + 12 * (10 * v + 1) ** 2


def root(v, bits):
    """Solve (norm-1)/8 uniformly at a low cut."""
    u = 0
    precision = 1
    while precision < bits:
        precision = min(2 * precision, bits)
        mod = 1 << precision
        u = (u - ((norm(u, v) - 1) // 8) * pow(20 * u + 5, -1, mod)) % mod
    return u


def reduced(u, v, band, mod, width):
    """LLL on polynomials vanishing modulo mod, in the order MONOMIALS."""
    a = pow(20 * u + 5, -1, mod)
    d = a * (300 * v + 30) % mod
    c = a * ((norm(u, v) - 1) // (8 * band) - mod // 2) % mod
    h = 10 * band * a % mod
    s, t = mod // band, mod // band**2
    assert t * band**2 == mod and s % band == 0
    # W = U + dV + c, f = W + h(U^2 + 15V^2).
    # Normalize W^2 - 2cf to have U^2 coefficient 1 modulo band^2.
    z = pow(1 - 2 * c * h, -1, band**2)
    basis = [
        (mod, 0, 0, 0, 0, 0),
        (0, mod, 0, 0, 0, 0),
        (0, 0, mod, 0, 0, 0),
        (0, s * c, s * d, s, 0, 0),
        (-t * z * c * c, 0, t * z * (d * d - 30 * c * h), 2 * t * z * d, t, 0),
        (c, d, 15 * h, 0, h, 1),
    ]
    weights = [width ** sum(exponents) for exponents in MONOMIALS]
    matrix = fmpz_mat(
        [
            [(x % mod if j < i else x) * weights[j] for j, x in enumerate(row)]
            for i, row in enumerate(basis)
        ]
    )
    det = mod**5 * width**8 // band**3
    assert matrix.det() == det
    rows = matrix.lll(gram="exact").tolist()
    rows = [tuple(map(int, row)) for row in rows]
    assert prod(sum(x * x for x in row) for row in rows) < (256 * det) ** 2
    rows.sort(key=lambda row: sum(x * x for x in row))
    plain = [tuple(x // w for x, w in zip(row, weights, strict=True)) for row in rows]
    return plain, c, d


def short_line(row, band, mod, width, c, d):
    """Extract the forced line from a sufficiently small quadratic part."""
    v2, uv, u2 = row[2:5]
    height = max(abs(v2), abs(uv), abs(u2))
    if height == 0:
        return row[5], row[1], -row[0]
    s = mod // band
    assert uv * uv == 4 * u2 * v2
    if u2:
        g = gcd(2 * u2, uv)
        p, r = 2 * u2 // g, uv // g
        factor = u2 // p**2
    else:
        p, r, factor = 0, 1, v2
    assert (u2, uv, v2) == (factor * p**2, 2 * factor * p * r, factor * r**2)
    step = s // (2 * (factor & -factor))
    assert band % step == 0 and (r - p * d) % step == 0
    assert 2 * width * (abs(p) + abs(r)) < step
    target = (-p * c + step // 2) % step - step // 2
    return p, r, target


def quadratic_classes(a, b, c, bits):
    """Disjoint t=t0+step*i, with coefficientwise divisibility on each."""
    stack = [(a, b, c, bits, 0, 1)]
    while stack:
        a, b, c, bits, t0, step = stack.pop()
        combined = a | b | c | (1 << bits)
        common = (combined & -combined).bit_length() - 1
        if common == bits:
            yield t0, step
            continue
        a, b, c = a >> common, b >> common, c >> common
        bits -= common
        for digit in (0, 1):
            value = c + digit * (b + a)
            if value % 2 == 0:
                stack.append(
                    (
                        2 * a,
                        b + 2 * a * digit,
                        value // 2,
                        bits - 1,
                        t0 + digit * step,
                        2 * step,
                    )
                )


def on_line(line, u, v, band, q, size):
    """Each return is one interval of hits. Its length suffices for the XOR."""
    p, r, target = line
    g = gcd(p, r)
    if not g or target % g:
        return
    p, r, target = p // g, r // g, target // g
    if p:
        y0 = target * pow(r, -1, abs(p)) % abs(p)
        x0 = (target - r * y0) // p
    else:
        x0, y0 = 0, target // r
    x, y = 4 * (u + band * x0) + 1, 10 * (v + band * y0) + 1
    dx, dy = 4 * band * r, -10 * band * p
    period = 1 << q
    a = 5 * dx * dx + 12 * dy * dy
    b = 10 * dx * x + 24 * dy * y
    c = 5 * x * x + 12 * y * y - period - 1
    for base, stride in quadratic_classes(a, b, c, q + 1):
        for digit in range(3):
            t0, step = base + digit * stride, 3 * stride
            if (x + t0 * dx) % 3 == 0:
                continue
            values = (a * step**2, step * (b + 2 * a * t0), c + t0 * (b + a * t0))
            assert all(value % (30 * period) == 0 for value in values)
            aa, bb, cc = (value // (30 * period) for value in values)
            disc = bb**2 + 4 * aa * (size - 1 - cc)
            if disc < 0:
                continue
            radius = isqrt(disc)
            lo = -((bb + radius) // (2 * aa))
            hi = (radius - bb) // (2 * aa)
            if lo <= hi:
                assert hi - lo <= 2 * isqrt(size) + 2
                yield x0, y0, r, -p, t0, step, range(lo, hi + 1)


def polynomial(row, constant):
    coeffs = dict(zip(MONOMIALS, row, strict=True))
    coeffs[0, 0] -= constant
    return POLYS.from_dict(coeffs)


def roots(poly, index):
    assert poly
    values = [0] * (int(poly.degrees()[index]) + 1)
    for powers, coeff in poly.to_dict().items():
        assert powers[1 - index] == 0
        values[powers[index]] = int(coeff)
    return [int(x) for x, _ in fmpz_poly(values).roots()]


def intersections(first, second):
    """Return an optional common line and the remaining isolated points."""
    common = first.gcd(second)
    assert common.total_degree() <= 1
    line = None
    if common.total_degree() == 1:
        terms = common.to_dict()
        line = tuple(int(terms.get(key, 0)) for key in ((1, 0), (0, 1), (0, 0)))
        line = line[0], line[1], -line[2]
        first, second = first // common, second // common
    if not first.total_degree() or not second.total_degree():
        return line, []
    isolated = []
    for v in roots(first.resultant(second, "u"), 1):
        a = first.subs({"v": v})
        b = second.subs({"v": v})
        for u in roots(a or b, 0):
            if first(u, v) == second(u, v) == 0 and common(u, v) != 0:
                isolated.append((u, v))
    return line, isolated


def levels(row, width, mod):
    bound = sum(
        abs(x) * width ** sum(exponents)
        for x, exponents in zip(row[1:], MONOMIALS[1:], strict=True)
    )
    return range(-((bound - row[0]) // mod), (row[0] + bound) // mod + 1)


def row_hits(q, size, bits, v, stats):
    band = 1 << bits
    mod = 1 << (q - 2 - bits)
    u = root(v, bits)
    top = 1 + (1 << q) * (1 + 30 * (size - 1))
    width = 1 + isqrt(top // 5) // (4 * band)
    rows, c, d = reduced(u, v, band, mod, width)
    if size == WIDTH and bits == (5 * (q // 2) + 127) // 8:
        first, second = rows[:2]
        weights = [width ** sum(powers) for powers in MONOMIALS]

        def small(row):
            return (
                6 * sum((x * w) ** 2 for x, w in zip(row, weights, strict=True))
                < mod**2
            )

        assert small(first)
        force_line = not small(second)
        levels1 = levels2 = range(1)
    else:
        # At small exponents the asymptotic size bounds need not hold.
        # Intersect every relevant multiple of the modular equations.
        first = next(row for row in rows if any(row[1:]))
        pivot = next(i for i in range(1, 6) if first[i])
        second = next(
            row
            for row in rows
            if any(row[i] * first[pivot] != first[i] * row[pivot] for i in range(1, 6))
        )
        levels1, levels2 = levels(first, width, mod), levels(second, width, mod)
        force_line = False
    line_list = []
    points = []
    if levels1 == range(1) and not any(first[2:5]):
        stats["linear"] += 1
        line_list.append(short_line(first, band, mod, width, c, d))
    elif force_line:
        assert 8 * width * max(map(abs, first[2:5])) < mod // band
        stats["short"] += 1
        line_list.append(short_line(first, band, mod, width, c, d))
    else:
        stats["equations"] += 1
        for a, b in product(levels1, levels2):
            stats["pairs"] += 1
            line, isolated = intersections(
                polynomial(first, a * mod), polynomial(second, b * mod)
            )
            if line is not None:
                stats["common"] += 1
                line_list.append(line)
            points.extend(isolated)
    for line in line_list:
        for x, y, dx, dy, base, step, domain in on_line(line, u, v, band, q, size):
            stats["intervals"] += 1
            stats["line hits"] += len(domain)
            for t in domain:
                points.append((x + dx * (base + step * t), y + dy * (base + step * t)))
    for x, y in points:
        full_u, full_v = u + band * x, v + band * y
        j, remainder = divmod(norm(full_u, full_v) - 1 - (1 << q), 30 << q)
        if not remainder and 0 <= j < size:
            yield full_u, full_v, j


def direct(q, size):
    """Independently enumerate the positive pairs at every label."""
    for j in range(size):
        n = 1 + (1 << q) * (1 + 30 * j)
        for y in range(1, isqrt(n // 12) + 1):
            x = isqrt((n - 12 * y * y) // 5)
            if 5 * x * x + 12 * y * y == n:
                x = x if x % 4 == 1 else -x
                signed_y = y if y % 10 == 1 else -y
                yield (x - 1) // 4, (signed_y - 1) // 10, j


def witness(q, j):
    """Produce a known row at a moderate exponent for full-width checks."""
    n = 1 + (1 << q) * (1 + 30 * j)
    assert fmpz(n).is_prime()
    r = int(fmpz(-15).sqrtmod(n))
    r += (-r * pow(n, -1, 5) % 5) * n
    a, b = 5 * n, min(r, 5 * n - r)
    while b * b > 5 * n:
        a, b = b, a % b
    c = isqrt((5 * n - b * b) // 15)
    assert b * b + 15 * c * c == 5 * n and b % 5 == c % 2 == 0
    x, y = b // 5, c // 2
    x = x if x % 4 == 1 else -x
    y = y if y % 10 == 1 else -y
    return (x - 1) // 4, (y - 1) // 10, j


def checks():
    m = EXPONENT // 2
    bits = (5 * m + 127) // 8
    r = m - bits - 1
    w = m - bits + 13
    assert bits == 103_810_269
    assert 2 * r - bits == 20_762_003
    assert 15 + 6 * w - 3 * bits == r - 28
    assert 5 * bits > 3 * m and 4 * bits >= 2 * m - 2
    print("Row, R, width and T exponents", bits, r, w, 2 * r - bits)
    # Exercise a synthetic short rank-one equation on a small model.
    band = 1 << 30
    mod = 1 << 66
    t = mod // band**2
    row = tuple(t * x for x in (9, -36, 36, 12, 1, -6))
    assert short_line(row, band, mod, 1 << 12, -3, 6) == (1, 6, 3)
    # Include singular roots and quadratics with a common power of two.
    for a, b, c in product(range(-4, 5), repeat=3):
        classes = list(quadratic_classes(a, b, c, 6))
        assert len(classes) <= 2
        actual = sorted(i for base, step in classes for i in range(base, 64, step))
        assert actual == [i for i in range(64) if (a * i * i + b * i + c) % 64 == 0]


def replay():
    checks()
    for q, size, bits in [(16, 8, 4), (20, 4, 6), (24, 4, 7), (28, 2, 8)]:
        stats = Counter()
        hits = [
            point
            for v in range(1 << bits)
            for point in row_hits(q, size, bits, v, stats)
        ]
        check = list(direct(q, size))
        assert sorted(hits) == sorted(check)
        print(q, size, len(hits), len(hits) % 2, dict(stats))
    for q, j in ((768, 85), (896, 180), (1024, 132)):
        bits = (5 * (q // 2) + 127) // 8
        point = witness(q, j)
        stats = Counter()
        hits = list(row_hits(q, WIDTH, bits, point[1] % (1 << bits), stats))
        assert point in hits
        for v in (0, 1, 2, (1 << bits) // 3, (1 << bits) - 1):
            assert not list(row_hits(q, WIDTH, bits, v, stats))
        print("Known row", q, bits, j, len(hits), dict(stats))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    replay()
