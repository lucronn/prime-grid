"""Check the finite covering and every shift with integer numerators."""

from fractions import Fraction as F
from math import prod

from gfn_family_carry_probe import DIRECTIONS, plan


def rounded(x, q):
    return (2 * x + q) // (2 * q)


def signed(x, q):
    return (x + q // 2) % q - q // 2


def rank(rows):
    # Exact row elimination over the rationals without a matrix library.
    matrix = [[F(x) for x in row] for row in rows]
    for i in range(len(matrix)):
        j = next(j for j in range(i, len(matrix)) if matrix[j][i])
        matrix[i], matrix[j] = matrix[j], matrix[i]
        for j in range(i + 1, len(matrix)):
            ratio = matrix[j][i] / matrix[i][i]
            matrix[j] = [x - ratio * y for x, y in zip(matrix[j], matrix[i], strict=True)]


def coverage(p, a):
    fields = [row[0] for row in p.fields]
    parts = [row[1] for row in p.fields[:5]]
    rows = []
    for direction in DIRECTIONS[a]:
        u = [4 * w for w in direction]
        r = sum(x * y for x, y in zip(parts, u, strict=True))
        row = u + [signed(a * r, p.s)]
        for j, (q, base, _, _) in enumerate(p.fields[5:]):
            if j != 3:
                row.append(signed(p.radix * r * pow(base, -1, q), q))
        rows.append(row)
    rank(rows)
    widths = [sum(map(abs, col)) for col in zip(*rows, strict=True)]
    assert all(5 * widths[i] < 2 * fields[i] for i in range(5))
    assert sum(F(widths[i], fields[i]) for i in range(5)) < F(3, 5)
    assert sum(widths[i] * parts[i] for i in range(5)) < 8 * p.s
    assert 10**9 * widths[5] < 6 * p.s
    fixed = [fields[i] for i in (5, 6, 7, 9, 10)]
    assert all(1000 * w < q for w, q in zip(widths[6:], fixed, strict=True))


def gaps(p):
    # For displacement s, reconstruct 4s as a dot plus an exact multiple
    # of T. Compute the difference in the two fixed-point numerators directly.
    fixed = [row[0] for row in p.fields[5:]]
    cofactors = [row[1] // p.s for row in p.fields[5:]]
    t = prod(fixed)
    assert t == p.t
    move = [4 * pow(c, -1, q) % q for c, q in zip(cofactors, fixed, strict=True)]
    unit = 1 << 48
    plans = []
    for a in (1, 3):
        coverage(p, a)
        rows = [rounded(a * c * unit, p.radix) for c in cofactors]
        level = rounded(a * t * (1 << 24), p.radix) << 24
        plans.append((rows, level))
    minimum = [unit, unit]
    crossed = [0, 0]
    for step in range(1, (241 * 1875 - 1) // 2 + 1):
        v = [signed(step * x, q) for x, q in zip(move, fixed, strict=True)]
        lift, rem = divmod(4 * step - sum(x * c for x, c in zip(v, cofactors, strict=True)), t)
        assert rem == 0
        for slot, (weights, level) in enumerate(plans):
            change = lift * level + sum(x * w for x, w in zip(v, weights, strict=True))
            if abs(change) * 10**8 <= 4 * unit:
                for j in (0, 1, 2, 4, 5):
                    q = fixed[j]
                    # Half-displacement exceeds 0.001 plus 0.6 |C mod q| / R.
                    if 500 * abs(v[j]) * (1 << 32) > q * ((1 << 32) + 600 * abs(signed(p.radix, q))):
                        direction = 1 if v[j] > 0 else -1
                        change += direction * (level * (cofactors[j] * q // t) - weights[j] * q)
                        crossed[slot] += 1
                        break
            assert abs(change) * 10**8 > 4 * unit
            minimum[slot] = min(minimum[slot], abs(change))
    print("Two exact ranks, displacements per multiplier, changed branches, minimum gaps",
          step, crossed, [x / unit for x in minimum])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    gaps(plan())
