"""Read one coarse residue cell of the signed prime family without scanning its labels."""
from collections import Counter, defaultdict
from math import gcd, isqrt
from random import Random
from time import process_time

from flint import ctx, fmpz, fmpz_mat

from grid_record_phasepair import primitive_points, reduce_point
from grid_translate_family import B, J, R


def dot(u, v):
    return sum(x*y for x, y in zip(u, v, strict=True))


def cross(u, v):
    x, y, z = u
    a, b, c = v
    return y*c-z*b, z*a-x*c, x*b-y*a


def plus(u, n, v):
    return tuple(x+n*y for x, y in zip(u, v, strict=True))


def squared(u):
    return dot(u, u)


def form(u, v):
    return u[0]*v[0] - 2*u[1]*v[1] - u[2]*v[2]


def divide(u, d):
    assert d and all(x % d == 0 for x in u)
    return tuple(x//d for x in u)


def short_columns(x, y, modulus, stride):
    """Homogeneous differences in (X,Y,Z) with stride dividing Z."""
    half = modulus//2
    inv = pow(x, -1, half)
    basis = fmpz_mat([[half, 0, 0], [2*y*inv % half, 1, 0],
                      [stride*inv % half, 0, stride]])
    reduced, change = basis.lll(transform=True)
    assert abs(change.det()) == 1 and change*basis == reduced
    return [tuple(map(int, r)) for r in reduced.tolist()]


def nearest(origin, step, normal):
    """Nearest integer coefficient for a projection with spacing above the diameter."""
    num, den = -dot(origin, normal), dot(step, normal)
    return plus(origin, (2*num+den)//(2*den), step)


def odd_root(square, bits):
    """An odd root modulo 2^bits, returned up to sign modulo 2^(bits-1)."""
    if square % 8 != 1:
        return None
    inv, known = 1, 3
    while known < bits:
        known = min(2*known-2, bits)
        inv = (inv*(3-square*inv*inv)//2) % (1 << known)
    half = 1 << (bits-1)
    root = square*inv % half
    assert (root*root-square) % (2*half) == 0
    return min(root, half-root)


def rulings(direction, step, height, stop, stats):
    """Two possible generator lines. Small denominators were already screened."""
    p, q, d = divide(direction, gcd(*direction))
    assert p*p-2*q*q == d*d and d % 2 and gcd(q, d) == 1
    if abs(d) <= 2*stop:
        stats["known or screened lines"] += 1
        return
    # Positive y and |z| < sqrt(2)*height fix the sign of the ruling.
    sign = 1 if p*d > 0 else -1
    j = ((-q-sign*p*height)*pow(q*step, -1, abs(d))+stop) % abs(d)-stop
    if j <= stop:
        z = 1+step*j
        x, y = p*z+2*sign*q*height, q*z+sign*p*height
        if x % d == y % d == 0:
            yield x//d, y//d, z


def line(origin, direction, step, height, stop, stats):
    a = form(direction, direction)
    b = 2*form(origin, direction)
    c = form(origin, origin)+2*height*height
    if not a:
        if not b:
            if not c:
                yield from rulings(direction, step, height, stop, stats)
        elif c % b == 0:
            yield plus(origin, -c//b, direction)
        return
    delta = b*b-4*a*c
    if delta < 0:
        return
    root = isqrt(delta)
    if root*root == delta:
        for sign in (-1, 1):
            t, rem = divmod(-b+sign*root, 2*a)
            if not rem:
                yield plus(origin, t, direction)


def candidates(x, y, r, b, k, stats):
    """Lift a single low residue, using two projections or a null-plane identity."""
    assert 0 <= k and 4*k+4*b+24 <= r and b >= 1
    stride = 1 << k
    modulus = 1 << (r-k)
    step = 1 << r
    height = step << b
    stop = isqrt(2 << (2*b))
    base = (x, y, 1)
    assert 0 <= x < modulus and 0 <= y < modulus and (x-y) % 4 == 1
    constant, rem = divmod(-form(base, base), 2*modulus)
    assert rem == 0 and x % 2
    half = modulus//2
    origin = (constant*pow(x, -1, half) % half, 0, 0)
    radius = 4*stride*(1 << b)
    first, second, third = short_columns(x, y, modulus, stride)
    normal = cross(first, second)
    volume = abs(dot(normal, third))
    assert volume == step//2 and volume**2 > (2*radius)**2*squared(normal)
    origin = nearest(origin, third, normal)
    if dot(normal, origin)**2 > radius**2*squared(normal):
        stats["empty at first projection"] += 1
        return
    if squared(normal) > (2*radius)**2*squared(first):
        stats["line queries"] += 1
        origin = nearest(origin, second, cross(normal, first))
        yield from line(plus(base, modulus, origin), tuple(modulus*t for t in first),
                        step, height, stop, stats)
        return
    assert max(squared(first), squared(second)) <= (4*radius)**2
    raw = divide(normal, stride)
    assert squared(raw) <= (512 << (2*b+k))**2
    normal = divide(raw, gcd(*raw))
    # The congruence forces this equality for any occupied plane.
    a, middle, c = normal
    if 2*a*a != middle*middle + 2*c*c:
        stats["empty by dual form"] += 1
        return
    assert a % 2 and c % 2 and middle % 4 == 0
    if dot(normal, plus(base, modulus, origin)):
        # The divisibility and area bounds in grid_sphere_bucket.md force zero.
        stats["empty offset planes"] += 1
        return
    stats["null planes through zero"] += 1
    yield from rulings((a, -middle//2, -c), step, height, stop, stats)


def read(x, y, r, b, k, allowed, stats):
    """Read additional points. The supplied set must screen through twice the index limit."""
    height = 1 << (r+b)
    modulus = 1 << (r-k)
    result = set()
    for u, v, z in candidates(x, y, r, b, k, stats):
        stats["proposed points"] += 1
        j, remainder = divmod(z-1, 1 << r)
        if remainder or j not in allowed:
            continue
        if u % modulus != x or v % modulus != y or not 0 < abs(u) < v:
            continue
        if gcd(u, v) != 1 or 2*v*v-u*u != 2*height*height-z*z:
            continue
        if (u, v) != reduce_point(z, height):
            result.add((j, u, v))
    assert len(result) <= 2
    return result


def check(r, b, k):
    """Enumerate the reference for every label. Query occupied and unrelated cells."""
    started = process_time()
    height = 1 << (r+b)
    limit = isqrt(2 << (2*b))
    modulus = 1 << (r-k)
    eligible, primes = set(), set()
    groups = defaultdict(set)
    for j in range(-limit, limit+1):
        z = 1 + (j << r)
        if j % 2 == 0 or z % 3 == 0:
            continue
        n = 2*height**2 - z*z
        factors = fmpz(n).factor()
        if min(p for p, _ in factors) <= 2*limit:
            continue
        eligible.add(j)
        if fmpz(n).is_prime():
            primes.add(j)
        known = reduce_point(z, height)
        points = primitive_points(n, factors)
        assert known in points
        for x, y in points:
            group = groups[x % modulus, y % modulus]
            if (x, y) != known:
                group.add((j, x, y))
    assert eligible
    random = Random(14_864_530)
    for _ in range(128):
        y = 2*random.randrange(modulus//2)
        x = odd_root(1+2*y*y, r-k+1)
        if (x-y) % 4 != 1:
            x = -x % modulus
        groups.setdefault((x, y), set())
    reference_time = process_time()-started
    parity = eligible.copy()
    stats = Counter()
    started = process_time()
    for (x, y), expected in groups.items():
        actual = read(x, y, r, b, k, eligible, stats)
        assert actual == expected
        for j, _, _ in actual:
            parity.symmetric_difference_update([j])
    elapsed = process_time()-started
    assert parity == primes
    labels = [fmpz(2*height**2-(1+(j << r))**2) for j in eligible]
    started = process_time()
    hits = sum(n.is_prime() for n in labels)
    direct = process_time()-started
    assert hits == len(primes)
    print("r, b, k, eligible, primes, cells, new points, CPU ms reference and queries",
          r, b, k, len(eligible), len(primes), len(groups), sum(map(len, groups.values())),
          round(1000*reference_time, 2), round(1000*elapsed, 2))
    print(dict(stats))
    print("All direct FLINT tests, CPU ms", round(1000*direct, 3))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    k = (R-4*B-24)//4
    assert J == isqrt(2 << (2*B)) and 2*J < 536_838_145
    assert 4*k+4*B+24 <= R < 4*k+4*B+28
    print("Bits dropped below T, old and new cell count exponents", k, R+B-1, R-k-1)
    for case in ((40, 4, 0), (44, 3, 2), (48, 5, 1), (56, 5, 3)):
        check(*case)
