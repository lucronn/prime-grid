"""Output-sensitive scan of the exceptional product congruence."""
from collections import Counter
from math import isqrt, log2, log, sqrt

from quadratic_line_radius_strip_annulus import advance, ceil_div, determinant, dot, reduce_plane
from quadratic_line_radius_strip_singular_grid_cmspinjoin import palindromes, raw_labels


def interval(value, step, bound, lo, hi):
    if step < 0:
        value, step = -value, -step
    if not step:
        return (lo, hi) if abs(value) <= bound else (1, 0)
    return max(lo, ceil_div(-bound-value, step)), min(hi, (bound-value)//step)


def pairs(k, r, w, counts):
    q = 1 << r
    left, right = isqrt((4 << k)-1), isqrt((8 << k)-1)
    radius = left*left+right*right
    result = set()
    for t0 in range(1, q, 4):
        inverse = pow(t0, -1, q)
        v0 = w*inverse % q
        carry = (w-t0*v0)//q
        origin = t0, v0+q*(carry*inverse % q)
        first = q, q*(-v0*inverse % q)
        second = 0, q*q
        short, other = reduce_plane(first, second, 1, 0, 1, 1, counts)
        step = determinant(short, other)
        assert step == q**3
        start = determinant(short, origin)
        limit = isqrt(dot(short, short)*radius)
        low, high = ceil_div(-limit-start, step), (limit-start)//step
        counts["seeds"] += 1
        counts["line visits"] += high-low+1
        assert (max(0, high-low))**2 * step <= 5*radius
        for i in range(low, high+1):
            x, y = advance(origin, other, i)
            # An integral nonzero component has absolute value at least one.
            extent = abs(x)+abs(y)+left+right
            lo, hi = interval(x, short[0], left, -extent, extent)
            lo, hi = interval(y, short[1], right, lo, hi)
            counts["empty"] += lo > hi
            counts["extra points"] += max(0, hi-lo)
            for j in range(lo, hi+1):
                t, v = advance((x, y), short, j)
                assert t % 4 == v % 4 == 1 and (t*v-w) % (q*q) == 0
                assert (t, v) not in result
                counts["lost carry"] += carry % q != 0
                result.add((t, v))
    counts["pairs"] += len(result)
    area = sqrt(32)*(1 << k)/(q*q)
    error = q/4+10*sqrt(24*(1 << k)/q)
    assert abs(len(result)-area) <= error
    return result


def distribution():
    checks = Counter()
    for r in range(2, 13):
        q = 1 << r
        by_class = {}
        for w in (range(1, q, 4) if r <= 8 else (1, 5)):
            histogram = Counter()
            for t in range(1, q, 4):
                slope = -w*pow(t, -2, q) % q
                short, _ = reduce_plane((1, slope), (0, q), 1, 0, 1, 1, checks)
                histogram[dot(short, short)] += 1
            if w % 8 in by_class:
                assert histogram == by_class[w % 8]
            by_class[w % 8] = histogram
            total = 0
            for norm in sorted(histogram):
                total += histogram[norm]
                assert total <= 8*norm
                checks["thresholds"] += 1
            assert sum(n/sqrt(norm) for norm, n in histogram.items()) <= 2*sqrt(2*q)
            checks["distributions"] += 1
        if r >= 6 and r % 2 == 0:
            # At K=3r, t0=v0=w=1, the line y=-x alone overfills one seed.
            size = 1 << (3*r//2+1)
            on_line = sum(abs(1+q*x) < size and (1-q*x)**2 < 2*size*size
                          for x in range(-size//q-1, size//q+2))
            assert on_line == 4*isqrt(q) and on_line > 4*sqrt(32)
            checks["dense lines"] += 1
    print("Reduced seed distributions", dict(checks))


def check(k, stats):
    left = list(raw_labels(k))
    right = list(raw_labels(k+1))
    for r in range(2, k//2+1):
        modulus = 1 << (2*r)
        requests = range(1, modulus, 4) if r <= 4 else (1, 5, modulus//2+1, modulus-3)
        expected = {w: set() for w in requests}
        for t, _ in left:
            for v, _ in right:
                w = t*v % modulus
                if w in expected:
                    expected[w].add((t, v))
        for w, matches in expected.items():
            assert pairs(k, r, w, stats) == matches
            stats["addresses"] += 1
        if k <= 12:
            for t, a, b in palindromes(k):
                for v, c, d in palindromes(k+1):
                    z = (2*t*v-a*c-5*b*d)//4
                    u = (a*d-b*c)//2
                    selected = (t*v-z) % modulus == 0
                    assert selected == (u % (2 << r) == 0)
                    stats["words"] += 1
                    stats["long prefix"] += selected
                    if t*v % modulus in expected:
                        stats["wrong address"] += not selected


def price():
    k, r = 166490646, 55496857
    log_z = k+4-2*r
    alpha = (k+3)/log_z
    # Use alpha at least one; all constants round up in the displayed inequalities.
    assert alpha > 1 and 2**alpha < 9
    lines = r-2+log2(1+(60*2**(k-3*r))**0.5)
    points = alpha+1+log_z+9*log2(1+log_z*log(2))
    print("Production seed exponent, line / point log2 bounds, alpha",
          r-2, lines, points, alpha)
    relative = 2.0**(3*r-k-4.5)+10*sqrt(24/32)*2.0**((3*r-k)/2)
    assert relative < 4.5e-11
    print("Area exponent, relative error bound", k-2*r+2.5, relative)


if __name__ == "__main__":
    for sizes in ((6, 8, 10, 12), (14, 16)):
        stats = Counter()
        for k in sizes:
            check(k, stats)
        assert stats["extra points"] and stats["lost carry"]
        print("Sizes", sizes, dict(stats))
    distribution()
    price()
