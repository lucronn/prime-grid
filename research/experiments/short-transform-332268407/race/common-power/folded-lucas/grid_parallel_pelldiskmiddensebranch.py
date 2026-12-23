"""Compute the dense Proth parity by interpolating its two-coordinate series."""

from collections import Counter
from math import isqrt
from time import process_time

from flint import ctx, fmpz_mat, fmpz_poly

from grid_parallel_pelldiskmiddensejump import EXPONENT, WIDTH, direct, norm, witness


def dimensions(d, t):
    return [(u, v, h) for h in range(t + 1) for u in (0, 1) for v in range(d + 1 - u)]


def extra_cost(q, d, bits):
    """Bits charged for label powers above t in the expansion."""
    return sum(
        max(0, s * bits - h * (q - 2))
        for h in range(1, 1 + 2 * d * bits // (q - 2))
        for s in range(1, 2 * d + 1)
    )


def cutoff(q, d, t):
    """A sufficient number of low bits for the joint or fixed-label method."""
    n = (2 * d + 1) * (t + 1)
    label_bits = WIDTH.bit_length() - 1
    # At worst the side bound is 2^(q/2+13) on the prize grid.
    side_bits = q // 2 + 13
    height = (
        d * (d + 1) * (t + 1) * side_bits + (2 * d + 1) * t * (t + 1) // 2 * label_bits
    )
    penalty = n * ((n + 2) // 4 + ((n - 1).bit_length() + 1) // 2 + 1)

    def enough(bits):
        extra = extra_cost(q, d, bits) if t else 0
        return (t + 1) * d * (2 * d + 1) * bits > height + penalty + extra

    # Only sufficiency at the returned cut matters.
    low, high = q // 4, q // 2
    assert enough(high)
    while low + 1 < high:
        mid = (low + high) // 2
        if enough(mid):
            high = mid
        else:
            low = mid
    assert enough(high)
    return high


def base_root(v, constant, bits):
    """Root u of 10u²+5u+constant+150v²+30v=0 modulo 2^bits."""
    value = constant + 150 * v * v + 30 * v
    u = value & 1
    known = 1
    while known < bits:
        known = min(bits, known * 2)
        mod = 1 << known
        u = (u - (10 * u * u + 5 * u + value) * pow(20 * u + 5, -1, mod)) % mod
    assert (10 * u * u + 5 * u + value) % (1 << bits) == 0
    return u


def multiply(left, right, mod):
    """Multiply truncated series in the row parameter z and the label j."""
    result = Counter()
    for (i, j), a in left.items():
        for (k, h), b in right.items():
            result[i + k, j + h] += a * b
    return {k: v % mod for k, v in result.items() if v % mod}


def jet(q, precision, bits, v0, fixed):
    """Substitute v=v0+Bz into the integral branch and retain the label variable."""
    B, mod = 1 << bits, 1 << precision
    coefficient = 1 << (q - 3)
    start = 2 - coefficient * (1 + 30 * (fixed or 0))
    u = base_root(v0, start, precision)
    inv = pow(20 * u + 5, -1, mod)
    rhs = {(1, 0): -(300 * v0 + 30) * B, (2, 0): -150 * B * B}
    if fixed is None:
        rhs[0, 1] = 30 * coefficient
    delta = {}
    for h in range(1 + ((precision - 1) // (q - 2) if fixed is None else 0)):
        for s in range(1 + (precision - 1 - h * (q - 2)) // bits):
            if h == s == 0:
                continue
            square = sum(
                x * delta.get((s - i, h - j), 0) for (i, j), x in delta.items()
            )
            value = inv * (rhs.get((s, h), 0) - 10 * square) % mod
            assert value % (1 << (s * bits + h * (q - 2))) == 0
            if value:
                delta[s, h] = value
    delta[0, 0] = u
    return delta, {(0, 0): v0, (1, 0): B}


def auxiliary(q, size, d, t, bits, v0, fixed=None):
    """Build the relation lattice from the jet and certify its short equation."""
    assert (fixed is None) == (t > 0)
    u, v = jet(q, 2 * d * bits, bits, v0, fixed)
    mod = 1 << (2 * d * bits)
    powers = [{(0, 0): 1}]
    for _ in range(d):
        powers.append(multiply(powers[-1], v, mod))
    monomials = dimensions(d, t)
    rows = []
    for i, k, h in monomials:
        base = multiply(u, powers[k], mod) if i else powers[k]
        rows.append({(a, b + h): value for (a, b), value in base.items()})
    positions = sorted(set().union(*rows))
    n = len(rows)
    # Compute the dual of the column span, which includes mod times every unit vector.
    basis = [[mod * int(i == k) for k in range(n)] for i in range(n)]
    basis.extend([[row.get(key, 0) for row in rows] for key in positions])
    H = fmpz_mat(basis).hnf()
    dual = (fmpz_mat(H.tolist()[:n]).transpose().inv() * mod).tolist()
    assert all(x.denominator == 1 for row in dual for x in row)
    lattice = [[int(x.numerator) for x in row] for row in dual]
    index = int(fmpz_mat(lattice).det())
    assert index > 0 and index & (index - 1) == 0
    baseline = (t + 1) * d * (2 * d + 1) * bits
    assert (
        baseline - (t + 1) * d * d
        <= index.bit_length() - 1
        <= baseline + (extra_cost(q, d, bits) if t else 0)
    )
    top = 1 + ((1 + 30 * (size - 1)) << q)
    side = (isqrt(top // 5) + 1) // 4 + 1
    weights = [side ** (i + k) * (size - 1) ** h for i, k, h in monomials]
    scaled = fmpz_mat(
        [[x * w for x, w in zip(row, weights, strict=True)] for row in lattice]
    )
    reduced = scaled.lll(gram="exact")
    best = min(reduced.tolist(), key=lambda row: sum(map(abs, row)))
    if sum(map(abs, best)) >= mod:
        return None
    coeffs = [int(x) // w for x, w in zip(best, weights, strict=True)]
    assert any(coeffs)
    for key in positions:
        assert (
            sum(c * row.get(key, 0) for c, row in zip(coeffs, rows, strict=True)) % mod
            == 0
        )
    return list(zip(monomials, coeffs, strict=True))


def specialize(equation, j, d):
    pair = [[0] * (d + 1) for _ in range(2)]
    for (i, k, h), value in equation:
        pair[i][k] += value * j**h
    return tuple(fmpz_poly(cs) for cs in pair)


def hits(q, j, bits, v0, relation):
    """Extract the common points with the norm by a univariate integer polynomial."""
    C, A = relation
    target = 1 + ((1 + 30 * j) << q)
    offset = fmpz_poly([2 - ((1 + 30 * j) << (q - 3)), 30, 150])
    equation = 10 * C**2 - 5 * A * C + offset * A**2 if A else C
    assert equation
    for v, _ in equation.roots():
        v = int(v)
        if v % (1 << bits) != v0:
            continue
        # This also handles simultaneous zeros of the two coefficient polynomials.
        discriminant = 25 - 40 * int(offset(v))
        if discriminant < 0:
            continue
        r = isqrt(discriminant)
        if r * r != discriminant:
            continue
        for numerator in {-5 + r, -5 - r}:
            u, remainder = divmod(numerator, 20)
            if not remainder and norm(u, v) == target and A(v) * u + C(v) == 0:
                yield u, v, j


def band_hits(q, size, d, t, bits, v0, stats, labels=None):
    common = auxiliary(q, size, d, t, bits, v0) if t else None
    if t and common is None:
        stats["uncertified"] += 1
    if labels is None:
        labels = range(size)
    for j in labels:
        relation = specialize(common, j, d) if common else None
        if not relation or not any(relation):
            stats["fixed"] += 1
            single = auxiliary(q, size, d, 0, bits, v0, j)
            assert single
            relation = specialize(single, j, d)
            assert any(relation)
        yield from hits(q, j, bits, v0, relation)


def determinant_checks():
    """Evaluate the translated Hankel determinant at independent dyadic centers."""
    count = 0
    for q, j in ((12, 3), (36, 79), (768, 85)):
        for v0 in (0, 1, 31, 72):
            for d in (1, 2, 3, 4, 8, 16):
                precision = d * d + 2
                # The argument in jet is v0+2z. Undo 2^k for each kth term.
                # Extra precision is needed for the entries at the largest k.
                expansion, _ = jet(q, precision + 2 * d, 1, v0, j)
                matrix = fmpz_mat(
                    [
                        [
                            expansion.get((i + k + 2, 0), 0) >> (i + k + 2)
                            for k in range(d)
                        ]
                        for i in range(d)
                    ]
                )
                assert int(matrix.det()) % (1 << (d * d + 1)) == 1 << (d * d)
                count += 1
    print("Determinants with exact valuation d²", count)


def replay():
    determinant_checks()
    for q, size, d, t, bits in [
        (12, 16, 2, 2, 7),
        (16, 16, 2, 2, 7),
        (20, 16, 2, 2, 8),
        (20, 4, 3, 2, 8),
        (12, 4, 4, 0, 6),
    ]:
        stats = Counter()
        start = process_time()
        result = [
            p
            for v0 in range(1 << bits)
            for p in band_hits(q, size, d, t, bits, v0, stats)
        ]
        seconds = process_time() - start
        direct_start = process_time()
        correct = list(direct(q, size))
        direct_seconds = process_time() - direct_start
        assert sorted(result) == sorted(correct)
        print(
            "Small",
            q,
            size,
            d,
            t,
            bits,
            dict(stats),
            len(result),
            seconds,
            direct_seconds,
        )
    for q, j in ((768, 85), (896, 180), (1024, 132)):
        point = witness(q, j)
        d, t = 2, 2
        bits = cutoff(q, d, t)
        stats = Counter()
        start = process_time()
        result = list(
            band_hits(q, WIDTH, d, t, bits, point[1] % (1 << bits), stats, [j])
        )
        assert point in result
        print("Sample", q, d, t, bits, dict(stats), len(result), process_time() - start)
    for d, t in [
        (2, 2),
        (3, 4),
        (4, 8),
        (8, 32),
        (12, 64),
        (2, 0),
        (4, 0),
        (8, 0),
        (16, 0),
        (64, 0),
        (8192, 0),
    ]:
        print("Grid size", d, t, cutoff(EXPONENT, d, t))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    replay()
