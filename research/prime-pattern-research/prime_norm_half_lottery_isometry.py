"""Cross-slot returns in signed norm disks and arithmetic of the list bound."""

from collections import Counter, defaultdict
from itertools import combinations, product
from math import gcd, isqrt


def norm(x, y):
    return 4*x*x + 3*y*y


def form(u, v):
    x, y, z, w = u
    a, b, c, d = v
    return 4*(x*a-z*c) + 3*(y*b-w*d)


def basis(rows):
    """Preserve the original spanning vectors for the signature check."""
    pivots = {}
    chosen = []
    for row in rows:
        reduced = row
        for j in range(len(row)):
            value = reduced[j]
            if not value:
                continue
            if j not in pivots:
                pivots[j] = reduced
                chosen.append(row)
                break
            old = pivots[j]
            reduced = tuple(old[j]*a-value*b for a, b in zip(reduced, old))
        if len(chosen) == len(row):
            break
    return chosen


def representations(n):
    """Independent representation builder at one exact label."""
    for x in range(-isqrt(n//4), isqrt(n//4)+1):
        remainder = n-4*x*x
        y = isqrt(remainder//3)
        if 3*y*y == remainder:
            yield x, y
            if y:
                yield x, -y


def direct(m, s, radius, start, matrix, shift):
    a, b, c, d = matrix
    h, k = shift
    returns = set()
    for anchor in range(s//m):
        labels = range(start+m*anchor, radius**2, s)
        points = [(i, x, y) for i, n in enumerate(labels) for x, y in representations(n)]
        for i, x, y in points:
            for j, z, w in points:
                if i != j and (z-a*x-b*y-h) % s == (w-c*x-d*y-k) % s == 0:
                    returns.add((anchor, i, j, x, y, z, w))
    return returns


def graph(s, radius, matrix, shift, stats):
    assert 2*radius < s
    a, b, c, d = matrix
    h, k = shift
    assert (norm(a, c)-4) % s == (norm(b, d)-3) % s == (8*a*b+6*c*d) % s == 0
    disk = []
    for x, y in product(range(-radius, radius+1), repeat=2):
        n = norm(x, y)
        if n >= radius**2:
            continue
        z = (a*x+b*y+h+s//2) % s-s//2
        w = (c*x+d*y+k+s//2) % s-s//2
        target = norm(z, w)
        if target >= radius**2:
            continue
        if (target-n) % s:
            stats["affine misses"] += 1
        else:
            disk.append((x, y, z, w))
    return disk


def signatures(disk, s, radius, stats):
    vectors = basis(disk)
    gram = [tuple(form(u, v) for v in vectors) for u in vectors]
    radical = len(vectors)-len(basis(gram))
    stats["radical", radical] += 1
    if all(form(u, u) == 0 for u in disk):
        return
    assert radical <= 1
    cells = defaultdict(list)
    for u in disk:
        word = tuple(2*form(u, v) for v in vectors)
        assert all(abs(value) < 4*radius**2 and value % s == 0 for value in word)
        cells[word].append(u)
    stats["signatures"] += len(cells)
    for points in cells.values():
        if len(points) == 1:
            continue
        assert radical == 1
        first, second = points[:2]
        step = [a-b for a, b in zip(second, first)]
        divisor = gcd(*step)
        step = [value//divisor for value in step]
        j = next(i for i, value in enumerate(step) if value)
        assert form(step, step) == 0
        assert all(form(step, v) == 0 for v in vectors)
        for point in points:
            t = (point[j]-first[j])//step[j]
            assert all(a+t*b == c for a, b, c in zip(first, step, point))
        stats["lines"] += 1


def panel(m, s, radius, start, multiplier):
    assert multiplier**2 % s == 1
    identity = (1, 0, 0, 1)
    diagonal = (multiplier, 0, 0, 1)
    reflection = tuple(entry*pow(31, -1, s) % s for entry in (-23, 18, 24, 23))
    matrices = (identity, (-1, 0, 0, 1), diagonal,
                (multiplier, 0, 0, multiplier), reflection)
    stats = Counter()
    for matrix, shift in product(matrices, ((0, 0), (2, 0))):
        disk = graph(s, radius, matrix, shift, stats)
        stats["graph"] += len(disk)
        signatures(disk, s, radius, stats)
        returns = set()
        for x, y, z, w in disk:
            source, image = norm(x, y), norm(z, w)
            if source == image or min(source, image) < start or (source-start) % m:
                continue
            i, remaining = divmod(source-start, s)
            j = (image-start)//s
            returns.add((remaining//m, i, j, x, y, z, w))
        assert returns == direct(m, s, radius, start, matrix, shift)
        if matrix == diagonal and shift == (0, 0):
            assert returns
        if matrix == identity and shift == (0, 0):
            assert not returns
        stats["returns"] += len(returns)
    assert stats["affine misses"] and stats["lines"]
    assert all(stats["radical", j] for j in range(3))
    print("disk", s, dict(stats))


def local():
    checks = Counter()
    for e in (10, 12, 16):
        for a, b in ((1, 0), (1, 2), (1, 4), (2, 1), (3, 2)):
            lead = norm(a, b)
            assert lead % 32
            checks["valuation four"] += (lead % 16 == 0)
            roots = [t for t in range(2**e) if (norm(1+t*a, 3+t*b)-31) % 2**e == 0]
            assert len({t % 2**(e//2-4) for t in roots}) <= 2
            checks["dyadic roots"] += len(roots)
    for p in (5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43):
        for x, y in ((1, 3), (2, 1)):
            base = norm(x, y)
            if base % p == 0:
                continue
            for a, b in product(range(p), repeat=2):
                if not (a or b):
                    continue
                count = sum((norm(x+t*a, y+t*b)-base) % p == 0 for t in range(p))
                assert count in (1, 2)
                if norm(a, b) % p == 0:
                    assert count == 1
                    checks["isotropic"] += 1
                checks["odd directions"] += 1
    assert checks["isotropic"] and checks["valuation four"]
    assert all(norm(1+t, 1+t) % 7 == 0 for t in range(7))
    print("local", dict(checks))


def physical():
    k = 166_096_420
    e_max = k-48_000_456
    signatures_bits = 4*(44+2+1)
    root_bits = 2_063_687+1
    line_bits = root_bits+2+458+2+e_max//2+4
    margin = k+400-line_bits-signatures_bits
    assert margin == 104_984_496
    print("signature bits, line bits, margin", signatures_bits, line_bits, margin)

    # Crude upper exponents, including rounding each local count upwards.
    tuples = 3*43+4*48
    divisor_bits = 5*560_000+(4*k+504+20)//21
    quadratic_margin = k+400-tuples-32-divisor_bits
    linear_margin = 48_000_000-251-1-tuples
    assert quadratic_margin > linear_margin == 47_999_427
    print("quadratic, linear margins", quadratic_margin, linear_margin)


def dot(p, q):
    return 4*p[0]*q[0]+3*p[1]*q[1]


def det(p, q):
    return p[0]*q[1]-p[1]*q[0]


def combine(p, q, a, b):
    return a*p[0]+b*q[0], a*p[1]+b*q[1]


def rotate(p, c, d):
    return combine(p, (-3*p[1], 4*p[0]), c, d)


def second_pair(s, p, q, r, t):
    anchor = norm(*p) % s
    assert all(norm(*z) % s == anchor for z in (q, r, t))
    i, j, k, other = [norm(*z)//s for z in (p, q, r, t)]
    assert i != j and k != other and k not in (i, j)
    a, b = combine(p, q, 1, 1), combine(p, q, 1, -1)
    first, second = combine(r, t, 1, 1), combine(r, t, 1, -1)
    values = (dot(b, first), det(a, first), dot(a, second), det(b, second))
    assert all(2*z % s == 0 for z in values)
    v, u, w, z = [2*value//s for value in values]
    h = 4*(i-j)
    c0, c1, d0, d1 = v+w, u+z, v-w, z-u
    assert combine(rotate(p, c0, c1), rotate(q, d0, d1), 1, 1) == (h*r[0], h*r[1])
    left, right = c0*c0+12*c1*c1, d0*d0+12*d1*d1
    if left*right == 0:
        position = i if left else j
        assert h*h != left+right
        assert h*h*norm(*r) == (left+right)*(anchor+s*position)
        return "ratio"
    alpha = c0*d0+12*c1*d1
    beta = c1*d0-c0*d1
    y = 12*(beta*dot(p, q)-alpha*det(p, q))
    linear = h*h-left-right
    constant = h*h*k-left*i-right*j
    a = 3*(4*left*right-linear**2)
    b = 3*(4*left*right*(i+j)-2*linear*constant)
    c = 3*(4*left*right*i*j-constant**2)
    assert y*y == a*anchor**2+b*s*anchor+c*s*s
    discriminant = b*b-4*a*c
    assert (2*a*anchor+b*s)**2-a*(2*y)**2 == discriminant*s*s
    if not a:
        assert b
        return "linear"
    if not discriminant:
        assert a < 0 and not y
        return "double root"
    return "quadratic"


def reflections():
    for s, radius, multiplier in ((240, 96, 31), (336, 120, 41)):
        matrix = (multiplier, 0, 0, -multiplier)
        classes = defaultdict(dict)
        for x, y, z, w in graph(s, radius, matrix, (0, 0), Counter()):
            source, image = norm(x, y), norm(z, w)
            if source % 24 == 7 and source < image:
                classes[source % s][source, image] = ((x, y), (z, w))
        stats = Counter()
        for pairs in classes.values():
            for ((p, q), (r, t)) in combinations(pairs.values(), 2):
                if norm(*r) in (norm(*p), norm(*q)):
                    r, t = t, r
                stats[second_pair(s, p, q, r, t)] += 1
        assert stats["quadratic"]
        print("two pairs", s, dict(stats))

    p, q = (1, 1), (31, -31)
    r, t = combine(p, q, 5, -4), combine(q, p, 5, -4)
    assert second_pair(240, p, q, r, t) == "linear"
    assert second_pair(240, p, q, (961, -961), (31, 31)) == "ratio"
    scales = (1, 31*241, 241, 31)
    points = [(n, n) for n in scales]
    assert all((31*a-b) % 240 == (31*b-a) % 240 == 0 for a, b in (scales[:2], scales[2:]))
    assert second_pair(240, *points) == "double root"

    # The involution (x,y) -> (x,120x-y) preserves Q modulo 240.
    column1, column2 = (1, 120), (0, -1)
    assert norm(*column1) % 240 == 4 and norm(*column2) % 240 == 3
    assert dot(column1, column2) % 240 == 120
    print("linear, ratio, double root, dyadic controls passed")


if __name__ == "__main__":
    panel(48, 240, 96, 271, 31)
    panel(48, 336, 120, 367, 41)
    panel(240, 1680, 100, 31, 41)
    local()
    physical()
    reflections()
