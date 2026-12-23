"""Compare the oriented four-coordinate count to the original square-target section."""

from collections import Counter, defaultdict
from math import gcd, isqrt

from quadratic_section import signed_index
from quadratic_theta_block import theta


def norm_pairs(limit):
    """Index Gaussian integers u+2iV with u=1 mod 4 and V odd."""
    pairs = defaultdict(list)
    radius = isqrt(limit)
    for u in range(1-4*((radius+1)//4), radius+1, 4):
        max_v = isqrt((limit-u*u)//4)
        for v in range(1, max_v+1, 2):
            pairs[u*u+4*v*v].extend([(u, v), (u, -v)])
    return pairs


def oriented(a_total, pairs, counts):
    """Index all integral solutions by their signed 4(uT+Vw)."""
    answers = defaultdict(list)
    for a in range(5, a_total, 8):
        c = (a_total-a)//2
        for u, v in pairs.get(a, ()):
            for w, t in pairs.get(c, ()):
                counts["norm points"] += 1
                z = 4*(u*t+v*w)
                x = a-2*c
                y = u*w-4*v*t
                assert x % 2 and y % 4 == 1 and z % 8 == 0
                assert x*x+8*y*y+2*z*z == a_total*a_total
                assert u*u+8*t*t+2*(w*w+2*v*v) == a_total
                assert 4*u*t+4*v*w == z
                answers[z].append((abs(x), abs(y)))
                if z > 0 and gcd(a_total, z) == 1:
                    counts["coprime positive points"] += 1
                    counts["shared norms"] += gcd(a, c) > 1
                    counts["imprimitive pairs"] += gcd(x, y) > 1
    return answers


def rotation(point):
    a, b, c, d = point
    return -d, a, b, c


def bilinear(point):
    a, b, c, d = point
    return a*(b-d)+c*(b+d)


def four_squares():
    bound = 511
    radius = isqrt(bound)
    sums = defaultdict(list)
    for a in range(-radius, radius+1):
        for b in range(-radius, radius+1):
            if a*a+b*b <= bound:
                sums[a*a+b*b].append((a, b))
    counts = Counter()
    pairs = norm_pairs(bound)
    for n in range(7, bound+1, 8):
        seen = set()
        signed = Counter()
        for i in range(n+1):
            for first in sums.get(i, ()):
                for second in sums.get(n-i, ()):
                    point = first+second
                    if point in seen:
                        continue
                    z = bilinear(point)
                    orbit = set()
                    for _ in range(8):
                        a, b, c, d = point
                        orbit.update([point, (a, -d, -c, -b)])
                        point = rotation(point)
                    assert len(orbit) == 16 and seen.isdisjoint(orbit)
                    assert all(bilinear(other) == z for other in orbit)
                    assert 2*z*z < n*n
                    seen.update(orbit)
                    counts["orbits"] += 1
                    if z % 8 == 0:
                        normal = [(a, b, c, d) for a, b, c, d in orbit
                                  if c % 4 == 2 and a % 4 == 1 and (b+d) % 8 == 2]
                        assert len(normal) == 1
                        a, b, c, d = normal[0]
                        assert (b-d) % 8 == 4
                        counts["normalized"] += 1
                        signed[z] += 1
        assert len(seen) == 8*sum(d for d in range(1, n+1) if n % d == 0)
        counts["points"] += len(seen)
        expected = oriented(n, pairs, Counter())
        assert signed == {z: len(values) for z, values in expected.items()}
    print("Four squares", dict(counts))


def replay():
    counts = Counter()
    failures = []
    pairs = norm_pairs(2047)
    for a in range(7, 2048, 8):
        generated = oriented(a, pairs, counts)
        maximum = isqrt((a*a-1)//2)
        if a < 512:
            for z in range(8, maximum+1, 8):
                expected = sorted(theta(a*a-2*z*z))
                if gcd(a, z) == 1:
                    assert all(y % 2 for _, y in expected)
                    assert sorted(generated[z]) == sorted(generated[-z]) == expected
                    counts["two-sided inputs"] += 1
                elif sorted(generated[z]) != expected:
                    counts["noncoprime mismatches"] += 1
                    if len(failures) < 3:
                        failures.append((a, z, expected, generated[z]))
        for spacing in (8, 16, 24, 32, 40, 48):
            slopes = range(1, maximum//spacing+1, 2)
            if not slopes:
                continue
            coprime = all(gcd(a, spacing*s) == 1 for s in slopes)
            reference = Counter()
            for s in slopes:
                n = a*a-2*(spacing*s)**2
                reference[signed_index(s)] = len(theta(n))
            if coprime:
                counts["coprime blocks"] += 1
            else:
                counts["noncoprime blocks"] += 1
            for width in (1, 2, 3, 5, 8):
                actual = Counter()
                for z, solutions in generated.items():
                    if (z-spacing) % (4*spacing) == 0:
                        # z/4 = uT+Vw, and z/spacing is the signed slope.
                        residue = ((z-spacing)//(4*spacing)) % width
                        actual[residue] += len(solutions)
                for residue in range(width):
                    wanted = sum(count for i, count in reference.items() if i % width == residue)
                    if coprime:
                        assert actual[residue] == wanted
                        counts["exact group checks"] += 1
                    else:
                        counts["negative checks"] += 1
                        counts["negative parity mismatches"] += (actual[residue]-wanted) % 2
    print("Gaussian norm checks", dict(counts))
    print("Noncoprime A, z, true pairs, generated pairs", failures)


if __name__ == "__main__":
    replay()
    four_squares()
