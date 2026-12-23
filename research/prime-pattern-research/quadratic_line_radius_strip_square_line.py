"""Count an interval of 5 mod 8 norms in a single squared-wheel progression."""

from collections import Counter, defaultdict
from itertools import accumulate
from math import gcd, isqrt, prod
from time import process_time

from quadratic_line_radius_strip_annulus import (
    advance, ceil_div, determinant, dot, reduce_plane,
)


def parameters(a, wheel):
    radius = 3**a
    W = 3**ceil_div(a, 2)*wheel
    while W**3 < radius**2:
        W *= 3
    step = 8*W*W
    residue = 1
    if wheel % 7 == 0:
        other = W*W//49
        residue += other*pow(other, -1, 49)
    residue += W*W*((5-residue) % 8)
    assert residue % 8 == 5 and residue % radius == 1
    assert wheel % 7 or residue % 49 == 2
    first = residue+step*ceil_div((radius**2+1)//2-residue, step)
    size = ceil_div(radius**2-first, step)
    return radius, W, residue, step, first, size


def low_pairs(W, residue):
    by_square = defaultdict(list)
    for z in range(W):
        by_square[4*z*z % W].append(z)
    for x in range(W):
        for z in by_square.get((residue-x*x) % W, ()):
            # Choose exactly one of each sign pair.
            yield x+W*((1-x)*W % 4), z+W*((1-z)*W % 4)


def lift(W, residue, x, z):
    g = gcd(x, W)
    h = W//g
    assert gcd(4*z, g) == 1
    carry, rem = divmod(residue-x*x-4*z*z, 8*W)
    assert rem == 0
    v = carry*pow(4*z, -1, g) % g
    inverse = pow(x//g, -1, h)
    u = (carry-4*z*v)//g*inverse % h
    slope = -4*z*inverse % h
    base = x+4*W*u, 2*z+8*W*v
    first = 4*W*h, 0
    second = 4*W*slope, 8*W*g
    assert determinant(first, second) == 32*W**3
    assert (dot(base, base)-residue) % (8*W*W) == 0
    return base, first, second


def disk_line(lattice, limit, counts):
    base, a, b = lattice
    short, other = reduce_plane(a, b, 1, 0, 1, 1, counts)
    step = determinant(short, other)
    bound = isqrt(dot(short, short)*limit)
    assert 2*bound < step
    intercept = determinant(short, base)
    k = ceil_div(-bound-intercept, step)
    distance = intercept+k*step
    if distance > bound:
        return None
    origin = advance(base, other, k)
    return dot(short, short), dot(short, origin), distance**2


def through(line, limit):
    length, projection, perpendicular = line
    available = length*limit-perpendicular
    if available < 0:
        return 0
    root = isqrt(available)
    return max(0, 1+(root-projection)//length+(root+projection)//length)


def prepare(radius, W, residue, counts):
    for x, z in low_pairs(W, residue):
        counts["seeds"] += 1
        unit = gcd(x, W) == 1
        counts["neither unit"] += not unit and gcd(z, W) > 1
        line = disk_line(lift(W, residue, x, z), radius**2-1, counts)
        if line is not None:
            counts["lines"] += 1
            yield line, unit


def direct(n):
    total = 0
    for x in range(1, isqrt(n)+1, 2):
        square = (n-x*x)//4
        z = isqrt(square)
        total += z*z == square and z % 2
    return total


def odd_power_data(n):
    result = []
    for p in range(3, isqrt(n)+1, 2):
        if p*p > n:
            break
        if n % p:
            continue
        exponent = 0
        while n % p == 0:
            n //= p
            exponent += 1
        result.append((p, exponent))
    if n > 1:
        result.append((n, 1))
    return result


def check(a, wheel, totals):
    radius, W, residue, step, first, size = parameters(a, wheel)
    counts = Counter()
    start = process_time()
    lines = list(prepare(radius, W, residue, counts))
    primes = [p for p in (3, 5, 7) if W % p == 0]
    assert counts["seeds"] == W//prod(primes)*prod(
        p-1 if p % 4 == 1 else p+1 for p in primes)
    lower = [through(line, first-1) for line, _ in lines]
    setup = process_time()-start
    start = process_time()
    whole = sum(through(line, radius**2-1) for line, _ in lines)-sum(lower)
    query = process_time()-start
    start = process_time()
    labels = range(first, radius**2, step)
    expected = [direct(n) for n in labels]
    direct_time = process_time()-start
    assert len(expected) == size and sum(expected) == whole
    for n, value in zip(labels, expected):
        factors = odd_power_data(n)
        assert prod(p**e for p, e in factors) == n
        prime = factors == [(n, 1)]
        assert value % 2 == (prod(e+1 for p, e in factors)//2) % 2
        if prime:
            assert value == 1
        elif value % 2:
            assert len([p for p, e in factors if e % 2]) == 1
            counts["false marks"] += 1
        counts["primes"] += prime
    for j, target in enumerate(accumulate(expected, initial=0)):
        high = first+(j-1)*step if j else first-1
        values = [through(line, high)-low for (line, _), low in zip(lines, lower)]
        assert min(values, default=0) >= 0 and sum(values) == target
        counts["wrong one point"] += (target-sum(v > 0 for v in values)) % 2
        units = sum(v for v, (_, unit) in zip(values, lines) if unit)
        counts["wrong unit"] += (target-units) % 2
    counts.update({"prefixes": size+1, "labels": size, "points": whole,
                   "empty populations": size == 0})
    totals.update(counts)
    if a >= 9:
        print("a, wheel, W, H, seeds, lines, points, setup/upper/direct ms", a,
              wheel, W, size, counts["seeds"], len(lines), whole,
              *(round(t*1000, 3) for t in (setup, query, direct_time)))


if __name__ == "__main__":
    grand = Counter()
    for height in range(5, 11):
        for product in (1, 5, 7, 35):
            check(height, product, grand)
    assert grand["neither unit"] and grand["wrong unit"] and grand["empty populations"]
    assert grand["wrong one point"]
    print("Totals", dict(grand))
