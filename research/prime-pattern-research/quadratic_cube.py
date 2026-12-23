"""Binary Hilbert theta cube and exact signed residue queries on the square shell."""

from collections import Counter, defaultdict
from functools import cache
from math import isqrt

from primitive import multiply
from quadratic_gaussian import bilinear, norm_pairs, oriented


def shell_points(total):
    """Unrestricted four squares, preserving signs, zeros and permutations."""
    pairs = defaultdict(list)
    radius = isqrt(total)
    for a in range(-radius, radius+1):
        for b in range(-radius, radius+1):
            if a*a+b*b <= total:
                pairs[a*a+b*b].append((a, b))
    for norm, first in pairs.items():
        for left in first:
            for right in pairs.get(total-norm, ()):
                yield left+right


def hilbert(bound):
    radius = isqrt(bound)
    elements = set()
    for u in range(1-4*((radius+1)//4), radius+1, 4):
        limit = isqrt((bound-u*u)//2)
        for k in range(-limit, limit+1):
            elements.symmetric_difference_update([(u*u+2*k*k, u*k)])
    return elements


def direct_product(left, right, bound):
    result = set()
    for n, i in left:
        for m, j in right:
            if n+m <= bound:
                result.symmetric_difference_update([(n+m, i+j)])
    return result


@cache
def chebyshev(n):
    """Q_n in Y^n = P_n + Y Q_n for h=Y+Y^-1, packed over F2."""
    n = abs(n)
    if n < 2:
        return n
    # Q_2j=h Q_j^2, Q_(2j+1)=Q_j^2+Q_(j+1)^2.
    j = n//2
    q = chebyshev(j)
    if n % 2:
        q ^= chebyshev(j+1)
        return multiply(q, q)
    return multiply(q, q) << 1


def pair(e):
    return chebyshev(e-1), chebyshev(e)


def times(left, right):
    a, b = left
    c, d = right
    product = multiply(b, d)
    return multiply(a, c) ^ product, multiply(a, d) ^ multiply(b, c) ^ (product << 1)


def add(table, key, value):
    p, q = table.get(key, (0, 0))
    table[key] = p ^ value[0], q ^ value[1]


def transform(elements, odd):
    table = {}
    for norm, e in elements:
        add(table, (norm, e % odd), pair(e))
    return {k: v for k, v in table.items() if v != (0, 0)}


def transformed_cube(elements, odd, bound, counts):
    series = transform(elements, odd)
    counts["input cells"] += len(series)
    counts["input bits"] += sum(p.bit_count()+q.bit_count() for p, q in series.values())
    square = [(2*n, 2*i % odd, times(value, value)) for (n, i), value in series.items()
              if n*2 < bound and n % 8 == 3]
    output = {}
    for (n, i), left in series.items():
        if n % 8 != 1:
            continue
        for m, j, right in square:
            if n+m <= bound:
                counts["products"] += 1
                add(output, (n+m, (i+j) % odd), times(left, right))
    return {k: v for k, v in output.items() if v != (0, 0)}


def bit(poly, degree):
    return (poly >> degree) & 1


@cache
def inverse(width, offset):
    """Recover individual classes J modulo width from the shifted binomial moments."""
    assert width > 0 and width & (width-1) == 0
    rows = []
    for r in range(width):
        shift = (offset+r)//2
        row = sum(1 << j for j in range(width) if (j+shift) & r == r)
        rows.append(row | (1 << (width+r)))
    for col in range(width):
        pivot = next(i for i in range(col, width) if rows[i] >> col & 1)
        rows[pivot], rows[col] = rows[col], rows[pivot]
        for i in range(width):
            if i != col and rows[i] >> col & 1:
                rows[i] ^= rows[col]
    assert all(row % (1 << width) == 1 << j for j, row in enumerate(rows))
    return tuple(row >> width for row in rows)


def extract(value, step, width, residue, all_shifts=True):
    """Count e=step*(1+4i), i=residue mod width after the odd projection."""
    p, q = value
    power = step & -step
    assert power >= 2
    odd = step//power
    size = width & -width
    offset = odd//2 % 2
    index = (odd*residue+odd//4) % size
    mask = inverse(size, offset)[index]
    result = 0
    for r in range(size):
        if not (mask >> r & 1):
            continue
        degree = power*(2*r+1)
        result ^= bit(p, degree)
        shift = power
        while shift >= 2:
            result ^= bit(q, degree+shift-1)
            if not all_shifts:
                break
            shift //= 2
        if (offset+r) % 2 == 0:
            result ^= bit(q, degree-1)
    return result


def translated(value, step, width, residue):
    """One Dickson coefficient for the entire dyadic condition."""
    modulus = 4*step*width
    half = (modulus & -modulus)//2
    shift = (half-step*(1+4*residue)) % (2*half)
    _, q = times(value, pair(shift))
    return bit(q, half-1)


def odd_projection(step, width):
    return (step//(step & -step))*(width//(width & -width))


def synthetic():
    counts = Counter()
    first = None
    for e in range(-512, 513):
        value = pair(e)
        assert times(value, pair(-e)) == (1, 0)
        assert times(value, pair(1)) == pair(e+1)
        for step in (2, 4, 6, 8, 12, 20, 32, 40, 64, 128):
            for width in range(1, 13):
                modulus = odd_projection(step, width)
                for a in range(width):
                    delta = e-step*(1+4*a)
                    if delta % modulus:
                        continue
                    wanted = int(delta % (4*step*width) == 0)
                    assert extract(value, step, width, a) == wanted
                    assert translated(value, step, width, a) == wanted
                    counts["signed powers"] += 1
                    if extract(value, step, width, a, False) != wanted:
                        counts["missing correction failures"] += 1
                        if first is None or abs(e) < abs(first[0]):
                            first = (e, step, width, a)
    print("Signed tests", dict(counts), "smallest failure", first)


def cube_checks():
    bound = 511
    elements = hilbert(bound)
    square = direct_product(elements, elements, bound)
    assert square == {(2*n, 2*e) for n, e in elements if 2*n <= bound}
    cube = direct_product(elements, square, bound)
    target = {(n, e) for n, e in cube if n % 8 == 7}
    counts = Counter()
    counts.update({"theta terms": len(elements), "cube terms": len(cube)})
    groups = defaultdict(list)
    for spacing in (8, 16, 24, 32, 40, 48, 64, 136):
        for width in range(1, 13):
            groups[odd_projection(spacing//2, width)].append((spacing, width))
    all_counts = {}
    gaussian = norm_pairs(bound)
    for n in range(7, bound+1, 8):
        shell = Counter(bilinear(point) for point in shell_points(n))
        oriented_counts = oriented(n, gaussian, Counter())
        assert all(v % 16 == 0 for v in shell.values())
        assert {z: v//16 for z, v in shell.items() if z % 8 == 0} == {
            z: len(points) for z, points in oriented_counts.items()}
        expected = {z//2 for z, v in shell.items() if z % 8 == 0 and v % 32 == 16}
        assert expected == {e for m, e in target if m == n and e % 4 == 0}
        all_counts[n] = shell
        counts["shell points"] += sum(shell.values())
        counts["shells"] += 1
    for modulus, queries in groups.items():
        table = transformed_cube(elements, modulus, bound, counts)
        assert table == transform(target, modulus)
        counts["moduli"] += 1
        counts["output cells"] += len(table)
        for spacing, width in queries:
            for n, shell in all_counts.items():
                for a in range(width):
                    e0 = spacing//2*(1+4*a)
                    projected = table.get((n, e0 % modulus), (0, 0))
                    actual = extract(projected, spacing//2, width, a)
                    assert translated(projected, spacing//2, width, a) == actual
                    direct = sum(v for z, v in shell.items() if (z-2*e0) % (4*spacing*width) == 0)
                    assert actual == direct//16 % 2
                    counts["AP bits"] += 1
                    counts["ones"] += actual
    print("Joint cube checks", dict(counts))


if __name__ == "__main__":
    synthetic()
    cube_checks()
