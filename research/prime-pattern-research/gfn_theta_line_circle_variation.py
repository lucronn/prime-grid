"""Coverage checks for moving prime-point predictions on the actual types of starts."""

from collections import Counter, defaultdict
from fractions import Fraction
from math import ceil, floor, gcd, isqrt, sqrt

from gfn_theta_line_circle_discriminants import primes_through
from gfn_theta_line_circle_rectangle import auxiliary_bits, box, direct, projected


def clip(value, limit):
    return min(max(value, 0), limit)


def partition(points, radius):
    """Split a trajectory whenever accumulated coordinate change exceeds radius."""
    covered = []
    last = None
    variation = 0
    used = 0
    for j, coords in enumerate(points):
        if last is not None:
            change = sum(abs(x-y) for x, y in zip(last, coords))
            variation += change
            used += change
        if not covered or used > radius:
            covered.append([])
            used = 0
        covered[-1].append(j)
        last = coords
    assert len(covered) <= 1+variation/radius+1e-8
    return covered


def tracks(levels, d, axis, predictions, limit):
    root = sqrt(d)
    fourth = sqrt(root)
    vertical = min(limit, 2*limit/(root*fourth))
    narrow = []
    broad = []
    for n, center in zip(levels, predictions):
        if axis == 0:
            x = clip(center/root, limit)
            y = clip(fourth*sqrt(max(0, 2*x*x-n)), vertical)
        else:
            y = clip(center/fourth, vertical)
            x = sqrt((n+y*y/root)/2)
        narrow.append((x, y))
        broad.append((x if axis == 0 else y, sqrt(n)))
    return narrow, broad


def scan(n, d, axis, center, radius, order_limit):
    """Enumerate the proposed coordinate only, then check the least admissible order."""
    result = set()
    for value in range(max(0, ceil(center-radius)), floor(center+radius)+1):
        if axis == 0:
            u = value
            square = 2*u*u-d*n
            if square < 0:
                continue
            v = isqrt(square)
        else:
            v = value
            u = isqrt((d*n+v*v)//2)
        if 2*u*u-v*v != d*n or gcd(u, v) != 1:
            continue
        order = isqrt((u*u-1)//n)+1
        if order <= order_limit and order**2 < n and v <= n//(isqrt(order*order*n)+1):
            result.add((u, v))
    return result


def small_cells(levels, hits, d, axis, centers, limit, step, order_limit, counts):
    root, fourth = sqrt(d), sqrt(sqrt(d))
    narrow, broad = tracks(levels, d, axis, centers, limit)
    radius = step**2/(64*limit)
    for j, n in enumerate(levels):
        found = scan(n, d, axis, centers[j], radius, order_limit)
        assert found == {p for p in hits[j].get(d, ()) if abs(p[axis]-centers[j]) <= radius}
        counts["queries"] += 1
        counts["misses"] += not found
    parts = partition(narrow, step/4)
    counts["joint_blocks"] += len(parts)
    for group in parts:
        base_x, base_y = narrow[group[0]]
        for j in group:
            for u, v in hits[j].get(d, ()):
                if abs((u, v)[axis]-centers[j]) > radius:
                    continue
                x, y = u/root, v/fourth
                assert abs(x-base_x) <= step/2+1e-8 and abs(y-base_y) <= step/2+1e-8
                counts["joint_hits"] += 1
                if axis == 0 and abs(y-narrow[j][1]) > radius+1e-8:
                    counts["linear_error_failed"] += 1
    for group in partition(broad, step/4):
        values = []
        for j in group:
            for u, v in hits[j].get(d, ()):
                if abs((u, v)[axis]-centers[j]) <= step/4:
                    values.append((u/root, v/fourth))
        if not values:
            counts["empty"] += 1
            continue
        xs, ys = zip(*values)
        assert max(xs)-min(xs) <= step+1e-8
        ratio = limit/step
        assert max(ys)-min(ys) <= 2*step*ratio**(5/8)+1e-8
        assert (max(ys)-min(ys))/fourth <= 2*sqrt(limit*step)+1e-8
        counts["broad_hits"] += len(values)


def grid(shift, odd, auxiliary, starts, order_limit):
    total = Counter()
    factor = (1 << shift)*odd
    first = next(w for w in (1, 5) if factor*w % 3 == 1)
    for k in (1, 4):
        for residue in range(auxiliary):
            levels = [1+factor*k*(first+6*j) for j in range(residue, starts, auxiliary)]
            limit = isqrt(max(levels))+1
            hits = []
            degrees = set()
            for n in levels:
                by_degree = defaultdict(set)
                if n % auxiliary == 0:
                    total["singular"] += 1
                for order in range(1, order_limit+1):
                    if order**2 >= n:
                        continue
                    horizontal, vertical = box(n, order)
                    actual = {(u, v) for u, v in direct(n, horizontal, vertical) if gcd(u, v) == 1}
                    expected = {(u, v) for u, v in projected(n, order, horizontal, vertical)
                                if gcd(u, v) == 1}
                    assert actual == expected
                    total["boxes"] += 1
                    for u, v in actual:
                        d = (2*u*u-v*v)//n
                        assert u*u <= n*d and v*v*d <= 2*n
                        by_degree[d].add((u, v))
                        degrees.add(d)
                        total["clips"] += u == horizontal or v == vertical
                hits.append(by_degree)
            for d in degrees:
                root = sqrt(d)
                for axis in (0, 1):
                    scale = root if axis == 0 else 1/root
                    paths = (
                        [sqrt(n/2)*scale for n in levels],
                        [n*scale/limit for n in levels],
                        [scale*(limit-sqrt(n)) for n in levels],
                        [scale*(limit if j >= len(levels)//2 else 0) for j in range(len(levels))],
                    )
                    for centers in paths:
                        small_cells(levels, hits, d, axis, centers, limit, limit/3, order_limit, total)
                        total["paths"] += 1
    assert total["singular"] and total["linear_error_failed"] and total["empty"]
    print("Shift, odd wheel, auxiliary, orders", shift, odd, auxiliary, order_limit, dict(total))


def failure_controls():
    # A monotone u can have an oscillating residual, even with N increasing.
    levels = [8*j+1 for j in range(5, 105)]
    centers = [sqrt((n+(j % 2)*4)/2) for j, n in enumerate(levels)]
    assert all(a < b for a, b in zip(centers, centers[1:]))
    full, single = tracks(levels, 1, 0, centers, 32)
    actual = len(partition(full, 1))
    forecast_only = len(partition([(p[0],) for p in single], 1))
    assert actual > 4*forecast_only
    # Exact square endpoint at a level 1 mod 8 with u odd and v=1.
    assert 2*5**2-1 == 49 and sqrt((49+1)/2) == 5
    assert abs(sqrt(2*5**2-49)-0) > abs(5-sqrt(49/2))
    jumps = partition([(0, 1), (0, 1), (1000, 1), (0, 1), (1000, 1)], 10)
    assert len(jumps) == 4
    print("Joint and one-axis blocks on a monotone path, jumped blocks", actual, forecast_only, len(jumps))


def exponents():
    x, t, radius = 166_096_418, 126_990_000, 87_880_000
    low_q, high_q = auxiliary_bits()[292_992]
    assert (low_q, high_q) == (7_355_404, 7_355_405)
    starts = 332_192_808-26-112_000_000-48_402_919-4-1-high_q
    assert starts == 164_434_453 and x+radius+6 <= 2*t
    low = 112_000_000+48_402_916+low_q
    high = 112_000_000+48_402_919+high_q
    count = 2_063_687+292_992
    assert 2_063_689+332_192_836//25 < 16_000_000
    assert x+1+12+5000 < low
    terms = (
        2*t-low+3*len(primes_through(4095)),
        count+(high+1)//2,
        count+5000+t+12-low//2,
    )
    cell = 40+2+max(terms)
    assert cell <= 86_235_890
    joint = 86_235_890+(x-t)+8+39_000_000+23+65_536-starts
    broad = 86_235_890+(x-t)+10+14_500_000+ceil((x-t)*5/8)+23+65_536-starts
    assert joint < -20_000 and broad < -20_000
    print("Class exponent, cell terms and ceiling, joint and one-axis log bounds",
          starts, terms, cell, joint, broad)

    paths = 19_400_000
    cutoff = 14_000
    union = 23+65_536-starts
    assert 10+7*(2*x+1) < 10*2**28
    assert 2_063_689+(2*x+1)//25 < 16_000_000
    low_cost = 86_235_890+cutoff+(x-t)+ceil((x-t)/2)+10+paths
    high_main = 41+2*x-low+28*256-7*cutoff
    high_error = 42+count+(high+1)//2+16_000_000+paths
    assert high_main+paths+union > 0
    assert max(low_cost, high_main, high_error)+2+union < -20_000
    print("Small multiplicity, large main and error with union",
          low_cost+union, high_main+union, high_error+union)


def tails():
    for last in (15, 64, 255):
        primes = primes_through(last)
        factors = [sum(d % p == 0 for p in primes) for d in range(1, last+1)]
        harmonic = sum(Fraction(1, d) for d in range(1, last+1))
        for cutoff in (1, 2, 3):
            cost = sum(Fraction(2**j, d) for d, j in enumerate(factors, 1) if j >= cutoff)
            moment = sum(Fraction(2**(8*j), d) for d, j in enumerate(factors, 1))
            assert cost*2**(7*cutoff) <= moment <= harmonic**256
    print("Finite multiplicity tails", 9)


if __name__ == "__main__":
    grid(3, 5, 7, 49, 4)
    grid(4, 35, 11, 77, 7)
    failure_controls()
    exponents()
    tails()
