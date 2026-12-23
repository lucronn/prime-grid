"""Check symbolic divisibility obstructions on the two-exponent grid."""

from itertools import combinations
from math import gcd
from time import process_time

import numpy as np
from flint import ctx, fmpz_poly

from grid_parallel_pelldiskmiddenserectspot import A, B, survivors


def full_grid(rows):
    count = 0
    for start in range(0, len(rows), 128):
        block = b"".join(
            row.to_bytes(1024, "little") for row in rows[start : start + 128]
        )
        unpacked = np.unpackbits(
            np.frombuffer(block, dtype=np.uint8), bitorder="little"
        )
        j, i = np.nonzero(unpacked.reshape(-1, 8192))
        assert (np.gcd(A // 2 + 2 * i, B + 4 * (start + j)) == 1).all()
        count += len(i)
    assert count == 5_776_044
    print("Coprime coordinates", count)


def bounds():
    assert A == 166096406 and B == 104795165
    assert (2 * 3) ** 8191 < 2**21174
    degree = 128
    interpolation = 26 * degree * (degree + 1) // 2 + 21174 + 26 * degree + 8
    assert interpolation < 240000
    assert degree * 240000 < (A - 2) // 4
    # log_2(3)>3/2 keeps the right side of the monic equation nonintegral at 3.
    assert 2 * degree * 240000 < 3 * ((B - 1) // 4)
    cubic = 3 * 240000 + 6
    lower_two = A // 2 - 2 * cubic
    # log_2(3)<8/5. Bound the absolute norm of the possible trace.
    trace_bits = 2 * lower_two // 3 - (8 * B // 30 + 1)
    assert trace_bits > 26000000 and 2 * (cubic + 3) < trace_bits
    assert 2 * (3 * cubic + 1) < 2 * lower_two // 3
    print("Interpolation upper bits, cubic 2-valuation, trace lower bits")
    print(interpolation, lower_two, trace_bits)


def cubic(points):
    """Return six times the interpolant at 0,1,2,3 using finite differences."""
    a, b, c, d = (value for value, _, _ in points)
    second = c - 2 * b + a
    third = d - 3 * c + 3 * b - a
    result = fmpz_poly(
        [
            6 * a,
            6 * (b - a) - 3 * second + 2 * third,
            3 * second - 3 * third,
            third,
        ]
    )
    for t, (value, _, _) in enumerate(points):
        assert result(t) == 6 * value
    return result


def valuation(n, p):
    exponent = 0
    while n % p == 0:
        exponent += 1
        n //= p
    return exponent


def degrees(polynomial):
    _, factors = polynomial.factor()
    return sorted(
        f.degree() for f, multiplicity in factors for _ in range(multiplicity)
    )


def reduced(rows):
    # This smaller origin preserves the two residues relevant to degree three.
    u, v = 90, 91
    scale = 2**u * 3**v
    x, y = 2 * u + 1, 4 * v + 1
    assert (x % 3, y % 3) == (A // 2 % 3, B % 3)
    points = sorted(
        (2**i * 3**j, i, j)
        for j in range(54)
        for i in range(70)
        if (rows[j] >> i) & 1 and gcd(x + 2 * i, y + 4 * j) == 1
    )[:16]

    checked = ambiguous = 0
    for group in combinations(points, 4):
        h = cubic(group)
        if h.degree() != 3:
            continue
        lead = abs(int(h[3]))
        dx, dy = valuation(lead, 2) - 1, valuation(lead, 3) - 1
        if (x + 2 * dx) % 3 == 0 and (y + 4 * dy) % 3 == 0:
            if not ambiguous:
                print("First exceptional cubic, 6h", group, h)
            ambiguous += 1
        assert degrees(6**4 + 12 * (scale * h) ** 4) == [12]
        checked += 1
    print("Irreducible cubic substitutions, ambiguous slopes", checked, ambiguous)
    assert ambiguous

    variable = fmpz_poly([0, 1])
    for degree in (1, 2, 4, 8):
        h = 1 + variable**degree
        assert degrees(1 + 12 * (scale * h) ** 4) == [4 * degree]
    for shift in range(4):
        h = 6 * (variable + shift) ** 3
        label = 1 + 12 * (scale * h) ** 4
        base = 2**122 * 3**123 * (variable + shift) ** 4
        assert label == 1 + base**3
        assert degrees(label) == [4, 4, 4]
        assert degrees(1 + 12 * (scale * (1 + h)) ** 4) == [12]
    print("Four power-of-two degrees and four translated cube controls checked")


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    mask = survivors()
    full_grid(mask)
    bounds()
    reduced(mask)
    print("CPU seconds", round(process_time() - start, 3))
