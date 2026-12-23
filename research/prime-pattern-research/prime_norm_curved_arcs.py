"""Five-point interpolation, tangent constraints and physical exponent checks."""

from collections import Counter
from itertools import accumulate, combinations, product
from math import gcd, prod

from prime_norm_curved import exact, valuation
from prime_norm_wheel_sampler import norm


def interpolation():
    stats = Counter()
    for gaps in product((1, 2, 3), repeat=4):
        indices = list(accumulate(gaps, initial=0))
        for center in indices:
            a, b = [i - center for i in indices if i != center][:2]
            projections = {}
            for linear, second in product(range(-2, 3), repeat=2):
                def coord(i):
                    return i * linear + second * i * (i - 1) // 2

                da, db = coord(center + a) - coord(center), coord(center + b) - coord(center)
                h = exact(2 * (b**2 * da - a**2 * db), a * b * (b - a))
                d = exact(2 * (a * db - b * da), a * b * (b - a))
                spread = max(abs(coord(i) - coord(center)) for i in indices)
                assert (h, d) == (2 * linear + (2 * center - 1) * second, second)
                assert abs(h) <= 8 * spread and abs(d) <= 4 * spread
                projections[linear, second] = [coord(i) for i in indices]
                stats["half-integral"] += d % 2
            for left, right in product(projections.values(), repeat=2):
                points = {(1 + x, 3 + y) for x, y in zip(left, right)}
                if len(points) > 1:
                    stats["recenterings"] += 1
                    stats["repeated images"] += len(points) < 5
        # Distinct images sharing a parameter class admit three intermediate indices.
        for a, b in combinations(indices, 2):
            if (b - a) % 4 == 0:
                line = list(range(a, b + 1, (b - a) // 4))
                assert len(line) == 5 and line[0] == a and line[-1] == b
                stats["mod four segments"] += 1
    print("arc interpolation", dict(stats))


def dot(p, v):
    return 4 * p[0] * v[0] + 3 * p[1] * v[1]


def check_map(indices, points, bits, z, stats):
    modulus = (3 * z**2) << bits
    assert len(set(points.values())) > 1
    assert all((norm(*p) - 31) % modulus == 0 for p in points.values())
    vandermonde = prod(j - i for i, j in combinations(indices, 2))
    remaining = bits - valuation(vandermonde)
    odd = z // gcd(vandermonde, z)
    for center, p in points.items():
        a, b = [i - center for i in indices if i != center][:2]
        da = [x - y for x, y in zip(points[center + a], p)]
        db = [x - y for x, y in zip(points[center + b], p)]
        h = tuple(exact(2 * (b*b*x - a*a*y), a*b*(b-a)) for x, y in zip(da, db))
        d = tuple(exact(2 * (a*y - b*x), a*b*(b-a)) for x, y in zip(da, db))
        coeffs = (4 * dot(p, h), 4 * dot(p, d) + norm(*h), 2 * dot(h, d), norm(*d))
        assert all(c * vandermonde % modulus == 0 for c in coeffs)
        assert all(t % odd == 0 for t in h + d)
        stats["odd loss needed"] += any(t % z for t in h + d)
        stats["half-integral hit"] += any(t % 2 for t in d)
        stats["nonconstant maps at vertex"] += not any(h)
        stats["coefficients needing determinant"] += any(c % modulus for c in coeffs)
        if remaining < 8:
            stats["short dyadic precision"] += 1
            continue
        f = remaining // 4 - 2
        assert all(t % (1 << (remaining // 2 - 2)) == 0 for t in d)
        assert all(t % (1 << f) == 0 for t in h)
        tangent = h if any(h) else d
        assert any(tangent)
        u = exact(tangent[0], odd << f)
        v = exact(tangent[1], odd << (f + 2))
        assert (p[0] * u + 3 * p[1] * v) % (odd << (remaining - f - 4)) == 0
        stats["tangent checks"] += 1


def arcs():
    stats = Counter()
    for bits, z in product((16, 21, 24, 29), (1, 5, 7, 35)):
        tangent = (z * 3) << ((bits - 1) // 2)
        rotate = (z * 3) << ((bits + 1) // 4)
        for name, spacing in (("linear", 1), ("stationary", 1), ("rotation", 1),
                              ("lost odd", z), ("half", 1 << (bits + 1))):
            indices = [spacing * t for t in range(5)]
            points = {}
            for j in indices:
                if name == "rotation":
                    radial = 1 - 6 * (rotate * j)**2
                    skew = rotate * j
                else:
                    radial = 1
                    skew = tangent * j
                    if name == "stationary":
                        skew *= j
                    if name == "lost odd":
                        skew //= z
                    if name == "half":
                        skew = (3 * z) * j * (j - 1) // 2
                points[j] = (radial - 9 * skew, 3 * radial + 4 * skew)
            check_map(indices, points, bits, z, stats)
            stats["maps"] += 1
    assert stats["odd loss needed"] and stats["half-integral hit"] and stats["nonconstant maps at vertex"]
    print("valid arcs", dict(stats))


def physical():
    w, k, z_lower = 111_070_072, 166_096_420, 55_025_889
    span = 150_000
    for r in (14_000_000, 28_000_000, 28_020_530):
        bits = w + r
        f = bits // 4 - 2
        d = bits - f - 4
        width = k + 3 - f - z_lower
        assert d < w and f > 10 * span
        assert width + 10 * span < d and width + 10 * span < 1 << 27
        volume = 2 * width - 2 - d - z_lower
        first = 916 + 10 + 4 + volume + 40 * span
        second = 916 + 10 + 2 + 27 + width - d + 20 * span
        bound = max(first, second) + 1
        if r == 14_000_000:
            assert volume > 0
        else:
            assert bound < -400_000
        print("r f d width volume log-tail-upper", r, f, d, width, volume, bound)


if __name__ == "__main__":
    interpolation()
    arcs()
    physical()

