"""Count primitive two-square orbits on fixed labels of the packed axis."""
from collections import Counter, defaultdict
from itertools import product
from math import gcd, isqrt, prod
from time import process_time

from flint import ctx, fmpz
from gmpy2 import primorial

from grid_affine_signs import (annulus, brute, cells, halves, local_lifts,
                               normals, projected, wraps)
from grid_axis_genus import SCALE, points, sparse_rows
from grid_eisenstein_wheel import segments


def fixed_sign(terms, modulus, bounds, stats):
    """Join the free sign sums after fixing both coordinate signs at three."""
    (offset_x, offset_y), *free = terms
    limit_x, limit_y = bounds
    split = len(free)//2
    left = halves(free[:split], modulus)
    right = halves(free[split:], modulus)
    stats["entries"] += len(left)+len(right)
    bins = defaultdict(list)
    for x, y in left:
        bins[x//(2*limit_x+1), y//(2*limit_y+1)].append((x, y))
    for x, y in right:
        x += offset_x
        y += offset_y
        for key in product(cells(x, limit_x, modulus), cells(y, limit_y, modulus)):
            for a, b in bins.get(key, ()):
                stats["inspected"] += 1
                tx = wraps(x+a, limit_x, modulus)
                ty = wraps(y+b, limit_y, modulus)
                if tx and ty:
                    stats["wraps"] += len(tx)*len(ty)
                    yield tx, ty


def circle(n, primes, stats, fold):
    """Use local representatives at 3 and 5 before reducing the lattice."""
    assert primes[:2] == (3, 5) and n % 3 == 2 and n % 5 == 1
    radius = prod(primes)
    assert gcd(n, radius) == 1
    modulus = radius*radius
    choices = []
    for p in primes:
        pairs = list(local_lifts(p, n))
        if fold and p == 3:
            pairs = [(x, y) for x, y in pairs if x % 3 == y % 3 == 1]
        if fold and p == 5:
            pairs = [(x, y) for x, y in pairs if y % 5 == 0]
        if fold and p in (3, 5):
            assert len(pairs) == 1
        other = modulus//(p*p)
        scale = other*pow(other, -1, p*p)
        choices.append([(x*scale % modulus, y*scale % modulus) for x, y in pairs])

    join = fixed_sign if fold else projected
    for vectors in product(*choices):
        stats["classes"] += 1
        x0 = sum(x for x, _ in vectors) % radius
        y0 = sum(y for _, y in vectors) % radius
        rows = normals(x0, y0, radius)
        u, v, w, z = rows
        terms = [((u*x+v*y) % modulus, (w*x+z*y) % modulus) for x, y in vectors]
        bounds = isqrt(n*(u*u+v*v)), isqrt(n*(w*w+z*z))
        for first, second in join(terms, modulus, bounds, stats):
            for x, y in annulus(first, second, rows, radius, n, n):
                assert x*x+y*y == n
                stats["points"] += 1
                if fold:
                    assert x % 3 == y % 3 == 1 and y % 5 == 0
                elif x < 0 or y < 0 or x % 2 == 0:
                    continue
                if gcd(x, y) == 1:
                    yield (abs(x), abs(y)) if x % 2 else (abs(y), abs(x))


def controls():
    """Compare both joins, a small square scan, the second form and FLINT."""
    primes = (3, 5, 7, 11, 13)
    heights = [SCALE*t for t in range(1, 481) if t % 3]
    labels = [1+h*h for h in heights]
    started = process_time()
    bits = [int(fmpz(n).is_prime()) for n in labels]
    print("FLINT primes and CPU ms", sum(bits), round(1000*(process_time()-started), 3))
    offsets = sparse_rows()
    started = process_time()
    second = [len(points(h, offsets)[0]) % 2 for h in heights]
    print("Second form CPU ms", round(1000*(process_time()-started), 3))
    assert bits == second
    runs = []
    for fold in (False, True):
        stats = Counter()
        started = process_time()
        pairs = [sorted(circle(n, primes, stats, fold)) for n in labels]
        print("Fold, counts and CPU ms", fold, dict(stats), round(1000*(process_time()-started), 3))
        runs.append((pairs, stats))
    (original, full), (orbits, reduced) = runs
    assert original == orbits and all(len(row) == len(set(row)) for row in orbits)
    assert full["classes"] == 4*reduced["classes"] and full["points"] == 8*reduced["points"]
    assert [len(row)**2 % 4 for row in orbits] == bits
    assert 0 < sum(bits) < len(labels)
    for n, row in zip(labels[:32], orbits[:32], strict=True):
        assert row == [(x, y) for _, x, y in brute(n, 1, 1)]
    print("Primitive count histogram", sorted(Counter(map(len, orbits)).items()))


def bounds():
    """Check both primorial endpoints and the finite exponents with integers."""
    lo, hi = 332_192_811, 340_581_418
    k_min, k_max = 4_518_326, 4_669_381
    for limit, count, bits in [(77_250_000, k_min, 111_437_193),
                               (80_000_000, k_max, 115_399_125)]:
        assert sum(len(block) for block in segments(limit)) == count
        assert (primorial(limit) >> 1).bit_length() == bits
        assert limit < 2**27
    assert 6*111_437_193 < 2*lo+k_min
    assert 6*(115_399_125-1) > 2*hi+k_max
    # log2 U lies between (b-k)/3 - 50 and (b-k)/3 + 6.
    assert 36 > 2**5 and 37 < 2**6
    assert 7*(lo-k_max-150) > 6*(lo+6)
    assert 1+(hi-k_min)//3+7 < 2**27
    assert lo-k_max-3*31 > 3*109_174_000
    # 30 bits from the divisor bound, 16 harmonic sums, ceil, and summation.
    allowance = 30+16*27+6+2
    assert allowance > 55 and k_min > 3*(1_505_000+allowance)
    print("Upper saving and lower list exponent", 1_505_000, 109_174_000)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions for the replay")
    ctx.threads = 1
    start = process_time()
    controls()
    bounds()
    print("Single-thread CPU seconds", round(process_time()-start, 3))
