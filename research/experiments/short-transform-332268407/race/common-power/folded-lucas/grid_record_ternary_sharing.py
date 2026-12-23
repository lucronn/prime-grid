"""Exact shared-divisor and coordinate tests for the saved seven-step candidates."""
import csv
from hashlib import sha256
from itertools import combinations
from math import gcd, prod
from time import process_time
from typing import NamedTuple

from flint import ctx, fmpz, fmpz_mod_ctx

from grid_strip_holdout import small_primes
from mersenne_grid_selection import GRID

CSV = GRID.with_name("Seven-step candidates.csv")
DIGEST = "85525ae2f91df262dde6be9c860a7f3266d87a08302fde65d7365f078e2273cb"
K = 169_513_344
CUTOFF = 1_048_575
G = ((0, 0, 2), (1, -1, 0), (1, 3, 0))
BLOCK = 32


class Start(NamedTuple):
    x: int
    y: int
    z: int
    s: int
    h: int
    e: int


def load(path):
    assert sha256(path.read_bytes()).hexdigest() == DIGEST
    points = []
    with path.open(newline="") as file:
        for row in csv.DictReader(file):
            x, y, z, e = (int(row[key]) for key in
                          ("start_x", "start_y", "start_z", "source_exponent"))
            assert int(row["plus_steps"]) == K and int(row["trial_division_through"]) == CUTOFF
            assert e in (23, 25, 27, 29, 31) and int(row["target_exponent"]) == e+2*K
            assert x*x+3*y*y+z*z == 1 << e and x*x+3*y*y == int(row["source_prime"])
            assert (x//2 % 4, y % 4, z % 4) == (1, 1, 1)
            points.append(Start(x, y, z, x+y+z, 1 << ((e-1)//2), e))
    assert len(points) == 1305
    mod_seven = power(K, 7)
    for point in points:
        x, y, _ = apply(mod_seven, point, 7)
        assert (x*x+3*y*y) % 7
    return points


def power(k, modulus):
    """Return G^k modulo the requested precision by direct matrix multiplication."""
    def multiply(a, b):
        cols = list(zip(*b))
        return [[sum(x*y for x, y in zip(row, col)) % modulus
                 for col in cols] for row in a]

    product = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    for digit in bin(k)[2:]:
        product = multiply(product, product)
        if digit == '1':
            product = multiply(product, G)
    return product


def apply(matrix, point, modulus):
    return tuple((a*point.x+b*point.y+c*point.z) % modulus for a, b, c in matrix)


def axis_gcd(point, k):
    bound = abs(point.s**2-(1 << point.e))
    assert bound > 0
    x, y, z = apply(power(k, bound), point, bound)
    assert (x+y+z-pow(2, k, bound)*point.s) % bound == 0
    return gcd(x, y, bound)


def collision_bound(a, b):
    """An integer multiple of the common gcd when the final planar pairs are primitive."""
    x, y, z, s, h, _ = a
    u, v, w, t, j, _ = b
    inner = x*u+3*y*v+z*w
    scale = 2*h*j
    center = 2*inner-3*s*t
    first, second = 3*h*t, 3*j*s
    parallel = scale*scale-inner*inner
    plus = (center-5*scale)**2-2*(first+second)**2
    minus = (center+5*scale)**2-2*(first-second)**2
    assert parallel > 0 and plus and minus
    return parallel*abs(plus*minus)


def check_block(point, k, modulus):
    """GCD with 49 times the normalized output using a two-trace ladder."""
    ring = fmpz_mod_ctx(modulus)
    left = ring(2)
    right = ring((modulus-3)//2)
    delta = -right
    for bit in bin(k)[2:]:
        odd = left*right+delta
        if bit == "0":
            left, right = left*left-2, odd
        else:
            left, right = odd, right*right-2
    x, y, z, s, _, e = point
    final = 3*s+2*(z-3*y)*left-2*(3*y-x)*right
    residue = fmpz(int(ring(49 << e)-final*final))
    return residue.gcd(modulus)


def controls(points):
    starts = points[::31]
    states = [p[:3] for p in starts]
    cases = pairs = shared = nonprimitive = 0
    for k in range(23):
        raw = []
        for point, (x, y, z) in zip(starts, states, strict=True):
            n = x*x+3*y*y
            assert n+z*z == 1 << (point.e+2*k)
            assert gcd(x, y) == axis_gcd(point, k)
            unit = gcd(x, y) == 1
            nonprimitive += not unit
            if unit:
                raw.append((point, n))
            cases += 1
        for (a, left), (b, right) in combinations(raw, 2):
            common = gcd(left, right)
            bound = collision_bound(a, b)
            assert bound % common == 0
            odd = fmpz(bound//(bound & -bound))
            assert check_block(a, k, odd) == gcd(49*left, int(odd))
            pairs += 1
            shared += common > 1
        states = [(2*z, x-y, x+3*y) for x, y, z in states]
    print("Control labels, nonprimitive, primitive pairs, shared", cases, nonprimitive, pairs, shared)


def check_hit(points, i, start, divisor):
    """Check the observed divisor by a direct matrix power and rule out a second hit."""
    assert fmpz(divisor).is_prime() and divisor > CUTOFF
    matrix = power(K, divisor)
    for j, other in enumerate(points):
        x, y, z = apply(matrix, other, divisor)
        residue = (x*x+3*y*y) % divisor
        assert residue == (pow(2, other.e+2*K, divisor)-z*z) % divisor
        assert (residue == 0) == (i == j)
    point = points[i]
    square = divisor**2
    x, y, z = apply(power(K, square), point, square)
    value = (x*x+3*y*y) % square
    assert value == (pow(2, point.e+2*K, square)-z*z) % square
    assert value and value % divisor == 0
    x, y, z = apply(power(K, 5), point, 5)
    assert (x*x+3*y*y)*pow(divisor, -1, 5) % 5 == 2
    partners = [j+2 for j in range(start, min(start+BLOCK, len(points)))
                if j != i and collision_bound(point, points[j]) % divisor == 0]
    assert len(partners) == 1
    print("One-sided hit, CSV line, source, divisor, quotient residue, partner line",
          i+2, (1 << point.e)-point.z**2, divisor, value//divisor, partners[0])


def all_pairs(points):
    assert all(axis_gcd(p, K) == 1 for p in points)
    print("Primitive labels, largest axis bound", len(points),
          max(abs(p.s*p.s-(1 << p.e)) for p in points))
    checks = pairs = largest = largest_bound = 0
    excluded = set()
    for i, point in enumerate(points):
        for start in range(0, len(points), BLOCK):
            pieces = []
            for j, other in enumerate(points[start:start+BLOCK], start):
                if i == j:
                    continue
                bound = collision_bound(point, other)
                largest_bound = max(largest_bound, bound.bit_length())
                pieces.append(bound//(bound & -bound))
            pairs += len(pieces)
            modulus = fmpz(prod(pieces))
            largest = max(largest, modulus.bit_length())
            if modulus > 1:
                remaining = check_block(point, K, modulus)
                while remaining % 7 == 0:
                    remaining //= 7
                if remaining != 1:
                    # A possible overlap can uncover a divisor of just one input.
                    check_hit(points, i, start, int(remaining))
                    excluded.add(i)
                checks += 1
    assert pairs == len(points)*(len(points)-1)
    assert excluded == {452, 1185}
    print("Unordered pairs, directed block checks, max pair bits, max block bits, remaining",
          pairs//2, checks, largest_bound, largest, len(points)-len(excluded))


def orders(points):
    """All powers of primes <=257 in eight possible group sizes at a prime."""
    radical = fmpz(prod(small_primes(257)))
    modulus = radical**32
    safe = modulus//radical
    matrix = power(K, int(modulus))
    records = []
    for i, point in enumerate(points):
        x, y, z = map(fmpz, apply(matrix, point, int(modulus)))
        n = (x*x+3*y*y) % modulus
        assert (n+z*z-pow(fmpz(2), point.e+2*K, modulus)) % modulus == 0
        traces = (2*x, x+3*y, x-3*y)
        sizes = [n-1, n+1] + [n+1+s*t for t in traces for s in (1, -1)]
        small = [size.gcd(modulus) for size in sizes]
        assert all(safe % part == 0 for part in small)
        records.append((i, [int(part) for part in small]))
    for j, name in enumerate(("N−1", "N+1", "N+1+2X", "N+1−2X", "N+1+X+3Y",
                              "N+1−X−3Y", "N+1+X−3Y", "N+1−X+3Y")):
        best, i = max((parts[j], i) for i, parts in records)
        print("Order, maximum smooth part, bits, CSV line", name, best, best.bit_length(), i+2)
    print("Maximum 2-adic valuations, N−1 and N+1",
          [max((r[j] & -r[j]).bit_length()-1 for _, r in records) for j in (0, 1)])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = process_time()
    data = load(CSV)
    controls(data)
    all_pairs(data)
    orders(data)
    print("CPU seconds", round(process_time()-start, 3))
