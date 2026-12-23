"""Check the three-phase rank argument and the four-slot factor projections."""

from collections import Counter
from itertools import combinations, combinations_with_replacement, product

from prime_norm_window_wheel_quarticlimb import CONFIRM_FIELDS, FIELDS
from prime_norm_window_wheel_quarticshears import conj, mul, norm, rank


def diff(x, y, p):
    return tuple((a-b) % p for a, b in zip(x, y))


def ratio(phases, p):
    a, b, c = phases
    numerator = diff(c, a, p)
    denominator = diff(b, a, p)
    result = mul(numerator, conj(denominator, p), p)
    inv = pow(norm(denominator, p), -1, p)
    return tuple(x*inv % p for x in result)


def differences(matrices, p):
    first, second, third = matrices
    return [[diff(x, y, p) for x, y in zip(matrix, first)] for matrix in (second, third)]


def pencil_rank(first, second, lam, p):
    """Use the underlying base-field matrix of the Gaussian extension."""
    real, imag = lam
    expanded = []
    for a, b in zip(first, second):
        left = [(y-real*x) % p for x, y in zip(a, b)]
        right = [imag*x % p for x in a]
        expanded.append(left+right)
        expanded.append([-v % p for v in right]+left)
    dimension = rank(expanded, p)
    assert dimension % 2 == 0
    return dimension//2


def multipliers(values, p):
    result = []
    for j, (x, y) in enumerate(values):
        prefix = [0]*(2*j)
        suffix = [0]*(2*(len(values)-j-1))
        result.extend([prefix+[x, -y % p]+suffix, prefix+[y, x]+suffix])
    return result


def production(p, rho):
    omega = mul(rho, rho, p)
    omega = mul(omega, omega, p)
    points = [(1, 0)]
    for _ in range(511):
        points.append(mul(points[-1], omega, p))
    assert len(set(points)) == 512 and all(norm(q, p) == 1 for q in points)
    assert (p+1) % 4 == 0
    assert norm(rho, p) == 1
    # i times a square of the generator is a norm-one root of -omega.
    root = mul((0, 1), mul(rho, rho, p), p)
    assert mul(root, root, p) == tuple(-x % p for x in omega)
    checks = 0
    for start in range(0, 512, 32):
        triple = [points[(start+i) % 512] for i in (0, 13, 127)]
        lam = ratio(triple, p)
        assert lam[1] != 0
        for width in (4, 12):
            matrices = []
            for q in triple:
                if width == 4:
                    values = []
                    for _ in range(width):
                        x, y = q
                        values.append(((1+x)*pow(4, -1, p) % p, y*pow(4, -1, p) % p))
                        q = (-y % p, x)
                else:
                    values = [q]*width
                matrices.append(multipliers(values, p))
            first, second = differences(matrices, p)
            assert rank(first, p) == rank(second, p) == 2*width
            assert pencil_rank(first, second, lam, p) == width
            assert pencil_rank(first, second, (lam[0], 0), p) == 2*width
            checks += 1
    print("Field, full-size pencils, rejected real ratios", p, checks, checks)


def planes(p, dimension=2):
    """Unique row-reduced bases of subspaces of k^4 of the chosen dimension."""
    for pivots in combinations(range(4), dimension):
        slots = [(i, j) for i, pivot in enumerate(pivots)
                 for j in range(pivot+1, 4) if j not in pivots]
        for entries in product(range(p), repeat=len(slots)):
            rows = [[int(j == pivot) for j in range(4)] for pivot in pivots]
            for (i, j), value in zip(slots, entries):
                rows[i][j] = value
            yield rows


def normalize(plane, slope, p):
    # Rows are factor forms on B+sA. Make their restriction to H the identity.
    a, b = slope
    forms = [[1, 0, a, -b % p], [0, 1, b, a]]
    (x, y), (z, w) = [[sum(u*v for u, v in zip(form, point)) % p
                       for point in plane] for form in forms]
    det = (x*w-y*z) % p
    if not det:
        return None
    inv = pow(det, -1, p)
    return [[inv*(r*u+s*v) % p for u, v in zip(*forms)] for r, s in ((w, -y), (-z, x))]


def partition_check(matrices, lam, p):
    """Vary the other plus label independently at each of three phases."""
    for partners in product((1, 2, 3), repeat=3):
        expanded = []
        for matrix, partner in zip(matrices, partners):
            plus, minus = matrix[:2], matrix[2:]
            blocks = [plus if label in (0, partner) else minus for label in range(4)]
            expanded.append([row for block in blocks for row in block])
        first, second = differences(expanded, p)
        joined = rank([x+y for x, y in zip(first, second)], p)
        pencil = pencil_rank(first, second, lam, p)
        assert joined-pencil >= 1
        if len(set(partners)) > 1:
            assert (joined, pencil) == (4, 2)


def gap_check():
    p = 7
    slopes = [(1, 0), (0, 1), (2, 2)]
    assert all(norm(z, p) == 1 for z in slopes)
    assert len({mul(z, z, p) for z in slopes}) == 3
    lam = ratio([conj(z, p) for z in slopes], p)
    assert lam[1]
    summary = Counter()
    excluded = 0
    for plane in planes(p):
        matrices = []
        for slope in slopes:
            plus = normalize(plane, slope, p)
            minus = normalize(plane, tuple(-x % p for x in slope), p)
            if not plus or not minus:
                excluded += 1
                break
            matrices.append(plus+minus)
        else:
            first, second = differences(matrices, p)
            assert rank(first, p) == rank(second, p) == 2
            joined = rank([a+b for a, b in zip(first, second)], p)
            pencil = pencil_rank(first, second, lam, p)
            assert joined-pencil >= 1
            if joined == 2:
                assert pencil == 1
                assert pencil_rank(first, second, (lam[0], 0), p) == 2
            if not summary[joined, pencil]:
                partition_check(matrices, lam, p)
            summary[joined, pencil] += 1
    total = (p*p+1)*(p*p+p+1)
    assert excluded+sum(summary.values()) == total and summary[2, 1]
    print("Two-planes, singular restrictions, rank distribution", total, excluded, sorted(summary.items()))
    print("Aligned partition triples checked", 27*len(summary))


def post_check():
    """Check the restriction to quadratic forms for every nonzero P in F_9^2."""
    p = 3
    phases = [(1, 0), (0, 1), (p-1, 0)]
    lam = ratio(phases, p)
    counts = Counter()

    def pair_product(x, y):
        return mul(x[:2], y[:2], p) + mul(x[2:], y[2:], p)

    def dimensions(rows):
        rotated = [pair_product(x, (0, 1, 0, 1)) for x in rows]
        closure = rank(rows+rotated, p)
        assert closure % 2 == 0
        return rank(rows, p), closure//2

    for dimension in range(1, 5):
        for basis in planes(p, dimension):
            products = [pair_product(x, y) for x, y in combinations_with_replacement(basis, 2)]
            h, a = dimensions(basis)
            w, b = dimensions(products)
            assert w >= h and b >= a
            maps = []
            for q in phases:
                columns = [pair_product(x, q+q) for x in products]
                maps.append(list(zip(*columns)))
            first, second = differences(maps, p)
            assert rank(first, p) == w
            assert rank([x+y for x, y in zip(first, second)], p) == 2*b
            assert pencil_rank(first, second, lam, p) == b
            counts[w+b > h+a] += 1
    assert sum(counts.values()) == 211 and counts[True]
    print("Post restrictions, strict improvements", sum(counts.values()), counts[True])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    for modulus, generator, _ in (*FIELDS, *CONFIRM_FIELDS):
        production(modulus, generator)
    gap_check()
    post_check()
