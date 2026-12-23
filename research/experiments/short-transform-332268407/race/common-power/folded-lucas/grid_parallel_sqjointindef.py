"""Rulings of x²+y²−t²=1, exact subset parity, and surviving-term bounds."""

from collections import defaultdict
from math import gcd, isqrt, prod
from random import Random
from time import process_time

from flint import arb, ctx, fmpz


def brute_circles(scale, selected):
    points = []
    lines = defaultdict(list)
    for j in sorted(selected):
        t = scale*j
        n = 1 + t*t
        before = len(points)
        for y in range(4, t + 1, 4):
            x = isqrt(n - y*y)
            if x*x + y*y != n:
                continue
            points.append((j, x, y))
            first = n // gcd(n, x + t*y, y - t*x)
            second = n // gcd(n, x - t*y, y + t*x)
            assert first*second == n
            d = min(first, second)
            assert d <= t
            lines[d, min(t % d, -t % d)].append((t, x, y))
        divisors = prod(e + 1 for _, e in fmpz(n).factor())
        assert 2*(len(points) - before) == divisors
    return points, lines


def sweep(scale, selected):
    """Use each rational rotation at most once for the entire subset."""
    largest = max(selected)
    limit = scale * largest
    roots = 0
    checks = 0
    answer = len(selected) % 2
    for a in range(1, isqrt(limit) + 1, 2):
        for b in range(2, isqrt(limit - a*a) + 1, 2):
            if gcd(a, b) != 1:
                continue
            d = a*a + b*b
            if gcd(d, scale) != 1:
                continue
            roots += 1
            r = (a*a - b*b)*pow(2*a*b*scale, -1, d) % d
            lower = (d + scale - 1)//scale
            for residue in (r, d - r):
                start = lower + (residue - lower) % d
                for j in range(start, largest + 1, d):
                    checks += 1
                    answer ^= j in selected
    return answer, roots, checks


def multiply(a, b):
    return [[sum(x*y for x, y in zip(row, col, strict=True))
             for col in zip(*b, strict=True)] for row in a]


def transpose(a):
    return [list(row) for row in zip(*a, strict=True)]


def conjugation(x, y, t):
    """An integral isometry from the base point (1,0,0) to the signed point."""
    if x % 4 != 1:
        x = -x
    a, b, c, d = (1+x)//2, (y+t)//2, (y-t)//2, (1-x)//2
    scale = gcd(a, c)
    u, v = a//scale, c//scale
    factor = b//u
    assert factor*u == b and factor*v == d
    g = [[u, -factor], [v, scale]]
    inverse = [[scale, factor], [-v, u]]
    assert multiply(g, inverse) == [[1, 0], [0, 1]]
    columns = []
    for basis in ([[1, 0], [0, -1]], [[0, 1], [1, 0]], [[0, 1], [-1, 0]]):
        image = multiply(multiply(g, basis), inverse)
        left, right = image[0][1], image[1][0]
        assert (left + right) % 2 == 0
        columns.append([image[0][0], (left + right)//2, (left - right)//2])
    assert columns[0] == [x, y, t]
    gram = [[1, 0, 0], [0, 1, 0], [0, 0, -1]]
    assert multiply(multiply(columns, gram), transpose(columns)) == gram


def pairing(d, root, p, q):
    """Normalize signs onto one ruling, then exhibit its integral shear."""
    def signed_point(point):
        t, x, y = point
        t = t if t % d == root else -t
        for a in (x, -x):
            for b in (y, -y):
                real, imag = a + t*b, b - t*a
                n = 1 + t*t
                if (real*d) % n or (imag*d) % n:
                    continue
                if real > 0:
                    return (a, b, t), (real*d//n, imag*d//n)
        raise AssertionError("Missing line")

    source, direction = signed_point(p)
    target, other = signed_point(q)
    assert direction == other
    a, b = direction
    k = source[2] - target[2]
    assert k % (2*d) == 0 and a*a + b*b == d*d
    rotation = [[a, -b, 0], [b, a, 0], [0, 0, d]]
    half = k*k//2
    shear = [[1, k, -k], [-k, 1 - half, half], [-k, -half, 1 + half]]
    raw = multiply(multiply(rotation, shear), transpose(rotation))
    assert all(x % (d*d) == 0 for row in raw for x in row)
    matrix = [[x//(d*d) for x in row] for row in raw]
    gram = [[1, 0, 0], [0, 1, 0], [0, 0, -1]]
    assert multiply(multiply(transpose(matrix), gram), matrix) == gram
    assert multiply(matrix, [[x] for x in source]) == [[x] for x in target]


def experiment():
    parity_counts = [0, 0]
    for mask in range(1, 16):
        subset = {value for i, value in enumerate((1, 5, 7, 11)) if mask >> i & 1}
        bit, _, _ = sweep(8, subset)
        points, _ = brute_circles(8, subset)
        assert bit == len(points) % 2
        parity_counts[bit] += 1
    print("Small subsets with parity zero and one", parity_counts)
    rng = Random(558213)
    for scale, maximum in ((8, 512), (40, 512), (520, 384), (8, 256)):
        selected = {j for j in range(maximum//2 + 1, maximum)
                    if gcd(j, 6) == 1 and rng.getrandbits(1)}
        assert min(selected)*scale > 2*maximum
        start = process_time()
        answer, roots, checks = sweep(scale, selected)
        elapsed = process_time() - start
        points, lines = brute_circles(scale, selected)
        assert answer == len(points) % 2
        for j, x, y in points:
            conjugation(x, y, scale*j)
        paired = 0
        for (d, root), group in lines.items():
            for i in range(1, len(group), 2):
                pairing(d, root, group[i-1], group[i])
                if d > 1:
                    paired += 2
        left = sum(len(row) % 2 for (d, _), row in lines.items() if d > 1)
        assert paired + left + len(selected) == len(points)
        assert answer == (len(selected) + left) % 2
        print("Scale, subset, points, nontrivial paired, left, parity, directions, tests, ms",
              scale, len(selected), len(points), paired, left, answer,
              roots, checks, round(1000*elapsed, 3))


def target():
    # Isolate the logarithmic moments by partial summation with BMOR.
    log2 = arb(2).log()
    low = 88*log2
    high = 14_000_000*log2
    cutoff = 41_000_000*log2
    epsilon = 1/(420*low)
    upper = []
    for j in range(4):
        integral = (high/low).log() if j == 0 else (1 - (low/high)**j)/j
        error = epsilon*(integral + 2*(low/high)**j/low)
        upper.append(integral + error)
        if j == 0:
            lower = integral - error
    log_product = lower - upper[0] / 2**88
    tilted = 2*upper[1] + 2*upper[2] + (arb(2).exp() - 5)*upper[3]
    tail = (tilted - 2*cutoff/high).exp()
    mean = log_product.exp()*(1 - tail) - 1
    second = (3*upper[0]).exp()
    subset = 350_000_000
    target_count = 100_000
    assert mean > 138_000 and second < arb(41)*10**14
    assert 2*(41_000_000*89 + 30*88) < (83_484_745 - 552_000)*88
    failure = (second + 1)/(subset*(mean - target_count - 1)**2)
    print("Prime reciprocal bounds", float(lower), float(upper[0]))
    print("Tail, mean lower, second upper, Chebyshev failure",
          float(tail), float(mean), float(second), float(failure))
    assert failure < arb(8)/1000
    population = 700_755_298
    mask_error = (-arb(2)*(population//2 - subset)**2/population).exp()
    assert mask_error < arb(1)/10**100
    assert 63_000_000 + 19_468_912 + 83_484_745 + 2 == 165_953_659
    assert 165_953_659 - 41_000_000 == 124_953_659
    bits = 166_096_408*subset*target_count
    print("Decimal EB, years at 320 GB/s", bits/8e18, bits/8/320e9/31557600)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 180
    started = process_time()
    experiment()
    target()
    print("CPU seconds", process_time() - started)
