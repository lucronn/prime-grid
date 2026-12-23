"""Evaluate a projected integer autocorrelation without expanding its ambient norm."""

from fractions import Fraction
from math import comb
from time import process_time

from flint import ctx, fmpz

from grid_parallel_pellnormread import WIDTH, M, lift, triangle, twist
from proth_cm58wraplognorm import modulus

# 12 times sum(i**p for i in range(n)), in ascending powers of n.
SUMS = ((0, 12), (0, -6, 6), (0, 2, -6, 4), (0, 0, 3, -6, 3))


def floor_moments(n, m, a, b):
    """Sum i**p * floor((a*i+b)/m)**q over 0 <= i < n, p+q <= 4."""
    linear, a = divmod(a, m)
    constant, b = divmod(b, m)
    v = {(p, 0): sum(c * n**j for j, c in enumerate(row)) // 12 for p, row in enumerate(SUMS)}
    v[4, 0] = n * (n - 1) * (2 * n - 1) * (3 * n * n - 3 * n - 1) // 30
    high = (a * (n - 1) + b) // m
    dual = floor_moments(high, a, m, m + a - b - 1) if high else {}
    for p in range(4):
        for q in range(1, 5 - p):
            correction = 0
            if high:
                correction = sum(
                    comb(q, j) * c * dual[j, k]
                    for j in range(q)
                    for k, c in enumerate(SUMS[p])
                    if c
                )
            assert correction % 12 == 0
            v[p, q] = v[p, 0] * high**q - correction // 12
    if not (linear or constant):
        return v
    return {
        (p, q): sum(
            comb(q, k) * comb(q - k, l) * linear**l * constant ** (q - k - l) * v[p + l, k]
            for k in range(q + 1)
            for l in range(q - k + 1)
        )
        for p, q in v
    }


def raw(a, r):
    """Compute C_r/Q at nonzero r < A using only the output width A."""
    assert 0 < r < a
    m = 2 * a
    # Weight at v=2i+1 is 6 m² times B_2(v/m).
    weights = (m * m - 6 * m + 6, 24 - 12 * m, 24)
    slope = 2 * r

    def part(offset):
        table = floor_moments(a, m, slope, offset)
        # z(z-m), z=slope*i+offset-m*floor((slope*i+offset)/m).
        terms = {
            (0, 0): offset * (offset - m),
            (1, 0): slope * (2 * offset - m),
            (2, 0): slope**2,
            (0, 1): m * (m - 2 * offset),
            (1, 1): -2 * m * slope,
            (0, 2): m * m,
        }
        return sum(
            w * c * table[p + j, k] for p, w in enumerate(weights) for (j, k), c in terms.items()
        )

    return Fraction(part(r) - part(r + a), 6 * m * m)


def literal(m, a):
    q = 2**m
    n = q * a // 4
    p = triangle(n)
    corr = (p * twist(p, n, -1)) % modulus(n)
    assert int(corr[0]) == n * (4 * n * n - 1) // 3
    t = lift(m, a)
    for r in range(1, a):
        index = (q // 4) * t * r % (2 * n)
        actual = int(corr[index % n]) * (1 if index < n else -1)
        assert actual == q * raw(a, r), (m, a, r, actual, q * raw(a, r))
    return a - 1


def main():
    ctx.threads = 1
    total = 0
    for a in (4, 8, 16, 32, 64, 128):
        b = a.bit_length() - 1
        for m in (b + 1, b + 2, b + 3):
            total += literal(m, a)
    print("Literal coefficients checked", total)
    assert [raw(64, r) for r in (2, 5, 8, 11)] == [2720, 372, 160, 76]
    for m in (7, 9, 11):
        print(
            "Prime positions in the four",
            m,
            [r for r in (2, 5, 8, 11) if fmpz((r << m) + 1).is_prime()],
        )
    assert M > WIDTH.bit_length()
    assert total == 738
    start = process_time()
    selected = {}
    for r in (2, 5, 8, 29, 1_000_001, 23_456_789, 132_459_125, 3 * WIDTH // 4 - 1):
        assert r % 3 == 2
        selected[r] = raw(WIDTH, r)
        print("Multiplier and projected coefficient divided by Q", r, selected[r])
    assert selected[2] == 201_487_636_602_438_151_045_120
    assert selected[3 * WIDTH // 4 - 1] == -WIDTH
    print("Target-scale projection CPU seconds", process_time() - start)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the replay")
    main()
