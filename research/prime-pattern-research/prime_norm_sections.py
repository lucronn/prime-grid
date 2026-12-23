"""Aligned sections of a norm lift, with independent small integer controls."""

from collections import Counter, defaultdict
from dataclasses import dataclass, replace
from itertools import product
from math import gcd, isqrt
from random import Random

from prime_norm_curved import conic, exact
from prime_norm_wheel_sampler import norm
from prime_row_origin import crt


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1]


def det(a, b):
    return a[0] * b[1] - a[1] * b[0]


def offset(a, n, b):
    return a[0] + n * b[0], a[1] + n * b[1]


def nearest(n, d):
    return (2 * n + d) // (2 * d)


def odd_basis(x, y, z):
    common = gcd(3 * y, z)
    quotient = z // common
    u = (0, quotient)
    v = (common, -x * pow(3 * y // common, -1, quotient) % quotient)
    while True:
        if dot(u, u) > dot(v, v):
            u, v = v, u
        v = offset(v, -nearest(dot(u, v), dot(u, u)), u)
        if dot(v, v) >= dot(u, u):
            break
    assert abs(det(u, v)) == z and 2 * abs(dot(u, v)) <= dot(u, u)
    return u, v


def direction(x, y, z):
    u, v = odd_basis(x, y, z)
    a, b = next(h for h in (u, v, offset(u, 1, v)) if h[0] % 2 and h[1] % 2)
    other = v if (a, b) == u else u
    if det((a, b), other) < 0:
        other = -other[0], -other[1]
    assert det((a, b), other) == z
    assert (x * a + 3 * y * b) % z == dot((x, 3 * y), other) % z == 0
    return (a, b), other


def odd_controls():
    stats = Counter()
    for z, first in product((1, 5, 7, 11, 35, 55, 385), (31, 127)):
        for x, y in conic(z, first):
            shortest, _ = odd_basis(x, y, z)
            h, other = direction(x, y, z)
            radius = isqrt(dot(shortest, shortest))
            assert all(u*u + v*v >= dot(shortest, shortest)
                       for u, v in product(range(-radius, radius + 1), repeat=2)
                       if (u or v) and (x*u + 3*y*v) % z == 0)
            assert z % gcd(*h) == 0
            stats["ambient common divisors"] += gcd(*h) > 1
            stats["zero coordinate"] += int(not x or not y)
            stats["lattices"] += 1
            for d in range(1, z + 1):
                if z % d:
                    continue
                root = isqrt(d - 1) + 1
                for r in (root, root + 2):
                    count = sum(gcd(u, v) == 1 and (x*u + 3*y*v) % d == 0
                                for u, v in product(range(-r, r + 1), repeat=2))
                    assert count * d <= 9 * r**2
                    stats["projective bounds"] += 1
    assert stats["ambient common divisors"] and stats["zero coordinate"]
    print("odd directions", dict(stats))


def root(a, b, c, period):
    """Unique zero of an even-leading, odd-linear quadratic modulo a power of two."""
    assert a % 2 == 0 and b % 2 == 1 and period & (period - 1) == 0
    t, mod = c % 2, 2
    while mod < period:
        mod = min(mod * mod, period)
        derivative = (2 * a * t + b) % mod
        t = (t - ((a * t + b) * t + c) * pow(derivative, -1, mod)) % mod
    assert ((a * t + b) * t + c) % period == 0
    return t % period


def interval(base, step, length):
    if step < 0:
        return interval(length - 1 - base, -step, length)
    return -(base // step), (length - 1 - base) // step


@dataclass
class Sections:
    width: int
    linear: tuple
    quadratic: int
    rhs: int
    divisor: int
    period: int
    along: tuple
    across: tuple
    origin: tuple

    def indices(self):
        """Inclusive bounds on cell index and row from the last included corners."""
        corners = [offset((u, v), -1, self.origin)
                   for u, v in product((0, self.width - 1), (0, self.width // 4 - 1))]
        cols = [det(p, self.across) // (self.divisor * self.period) for p in corners]
        rows = [det(self.along, p) for p in corners]
        return min(cols), max(cols), -(-min(rows) // self.divisor), max(rows) // self.divisor

    def row(self, j):
        start = offset(self.origin, j, self.across)
        x, y = start
        a, b = self.along
        leading = exact(self.quadratic * (a*a + 12*b*b), self.divisor)
        linear = exact(dot(self.linear, self.along) + 2 * self.quadratic * (a*x + 12*b*y),
                       self.divisor)
        carry = exact(dot(self.linear, start) - self.rhs, self.divisor)
        curved = exact(self.quadratic * (x*x + 12*y*y), self.divisor)
        t = root(leading, linear, carry + curved, self.period)
        return start, t, (leading, linear, carry, curved)

    def clipped(self, j):
        start, t, _ = self.row(j)
        lo, hi = interval(start[0], self.along[0], self.width)
        bottom, top = interval(start[1], self.along[1], self.width // 4)
        lower, upper = max(lo, bottom), min(hi, top)
        first = -((t - lower) // self.period)
        last = (upper - t) // self.period
        return start, t, first, last

    def inside(self, p):
        return 0 <= p[0] < self.width and 0 <= p[1] < self.width // 4

    def cell(self, i, j):
        start, t, _ = self.row(j)
        return offset(start, t + self.period * i, self.along)

    def center_cell(self):
        delta = offset((self.width // 2, self.width // 8), -1, self.origin)
        return (det(delta, self.across) // (self.divisor * self.period),
                det(self.along, delta) // self.divisor)


def sections(x, y, step, target, span, raised, along, other):
    s = (step & -step) // 4
    divisor = s * det(along, other)
    period = exact(raised, 8 * step * divisor)
    low = exact(target - norm(x, y), 2 * step) * pow(3 * y, -1, 4) % 4
    y += step * low
    rhs = exact(target - norm(x, y), 8 * step)
    linear = x, 3 * y
    assert dot(linear, along) % (2 * divisor) == divisor
    normal = s * other[0], s * other[1]
    across = offset(normal, -nearest(dot(normal, along), dot(along, along)), along)
    assert det(along, across) == divisor and dot(linear, across) % divisor == 0
    common = gcd(3 * y, divisor)
    t = rhs * pow(x, -1, common) % common
    rest = divisor // common
    u = exact(rhs - x*t, common) * pow(3 * y // common, -1, rest) % rest
    origin = t, u
    return low, Sections(span, linear, step // 2, rhs, divisor, period, along, across, origin)


def odd_examples(odd, first):
    points = sorted(conic(odd, first))
    extra = next((p for p in points if gcd(p[0], odd // 3) > 1 and gcd(p[1], odd // 3) > 1), None)
    return sorted(set(points[:8] + ([extra] if extra else [])))


def aligned_pair(x, y, odd, q, first, along, lift):
    top = 1 << q
    t = top // 4
    slope = (t - 3 * along[1]) * pow(along[0], -1, 2*t) % (2*t) + lift * (2*t)
    square = first * pow(4 * slope**2 + 3, -1, 2 * top) % (2 * top)
    assert square % 8 == 1
    # y = 1+4k gives k+2k²=(square−1)/8 mod 2^(q−2).
    dy = 1 + 4 * root(2, 1, -(square - 1) // 8, t)
    if lift:
        dy = -dy % top
    pair = crt({odd: x, top: slope * dy}), crt({odd: y, top: dy})
    assert (norm(*pair) - first) % (2 * odd * top) == 0
    assert (slope * along[0] + 3 * along[1]) % (2 * t) == t
    assert ((slope + t) * along[0] + 3 * along[1]) % (2 * t) == 0
    return pair


def verify_box(box, stats):
    i0, i1, j0, j1 = box.indices()
    by_rank, by_cell = [], []
    for j in range(j0, j1 + 1):
        start, t, first, last = box.clipped(j)
        for rank in range(max(0, last - first + 1)):
            by_rank.append(offset(start, t + (first + rank) * box.period, box.along))
        _, _, (a, b, c, d) = box.row(j)
        stats["empty rows"] += first > last
        stats["negative rows"] += j < 0
        stats["rows"] += 1
        stats["lost carry roots"] += root(a, b, d, box.period) != t
        stats["affine roots wrong"] += root(0, exact(dot(box.linear, box.along), box.divisor),
                                             c, box.period) != t
        for i in range(i0, i1 + 1):
            point = box.cell(i, j)
            if box.inside(point):
                by_cell.append(point)
    assert by_rank == by_cell and len(set(by_rank)) == len(by_rank)
    stats["hits"] += len(by_rank)
    stats["boxes"] += 1
    stats["empty boxes"] += not by_rank
    stats["endpoint losses"] += sum(x == box.width-1 or y == box.width//4-1 for x, y in by_rank)
    return by_rank


def small_boxes():
    stats = Counter()
    for w, q, r in ((10, 4, 2), (12, 5, 3), (13, 5, 3), (14, 6, 4)):
        for odd, first in product((3, 15, 21, 105), (31, 127)):
            m, step = odd << w, odd << q
            span = m // (4 * step)
            for z in sorted({1, odd // 3}):
                period = z << r
                for (x, y), lift in product(odd_examples(odd, first), (0, 1)):
                    along, other = direction(x, y, z)
                    pair = aligned_pair(x, y, odd, q, first, along, lift)
                    stats["wrong slope bit"] += 1
                    for tx, ty in ((0, 0), (1, 3)):
                        left, bottom = pair[0] + tx * m // 4, pair[1] + ty * m // 4
                        ref = defaultdict(set)
                        for u, v in product(range(span), repeat=2):
                            value = norm(left + step*u, bottom + step*v)
                            address, rem = divmod(value - first, m)
                            if not rem:
                                ref[address % period].add((u, v))
                        requested = {0, 1, *sorted(ref)[:2]}
                        for suffix in sorted(requested):
                            low, box = sections(left, bottom, step, first + suffix*m, span,
                                                m * period, along, other)
                            points = verify_box(box, stats)
                            actual = {(u, low + 4*v) for u, v in points}
                            assert actual == ref[suffix]
                            if gcd(x, z) > 1 and gcd(y, z) > 1:
                                stats["both nonunit"] += 1
                                stats["both nonunit hits"] += len(points)
                        for c in range(z):
                            low, box = sections(left, bottom, step, first + c*m, span, m*z, along, other)
                            histogram = [len(ref[h]) for h in range(c, period, z)]
                            hits, fine_rows = set(), 0
                            _, _, j0, j1 = box.indices()
                            for j in range(j0, j1 + 1):
                                start, t0, first_i, last_i = box.clipped(j)
                                fine_rows += 1
                                for i in range(first_i, last_i + 1):
                                    u, v = offset(start, t0 + i * box.period, box.along)
                                    hits.add((u, low + 4*v))
                            assert hits == set().union(*(ref[h] for h in range(c, period, z)))
                            assert max(histogram) - min(histogram) <= fine_rows
                            if min(histogram):
                                assert sum(histogram) <= len(histogram) * (min(histogram) + fine_rows)
                                stats["ratio checks"] += 1
                            stats["odd unions"] += 1
                            stats["empty completions"] += histogram.count(0)
    assert all(stats[k] for k in ("both nonunit hits", "negative rows", "endpoint losses",
                                  "lost carry roots", "affine roots wrong", "empty boxes"))
    print("clipped sections", dict(stats))


def large_tiles():
    rng = Random(20261219)
    stats = Counter()
    for w, r, odd, first in product((72, 96, 160), (2, 4), (15, 105, 1155), (31, 127)):
        q = (w + 2) // 3
        m, step = odd << w, odd << q
        z, span = odd // 3, m // (16 * step)
        x, y = rng.choice(odd_examples(odd, first))
        along, other = direction(x, y, z)
        pair = aligned_pair(x, y, odd, q, first, along, rng.randrange(2))
        period = z << r
        for suffix in (0, period - 1, period // 2, rng.randrange(period)):
            low, box = sections(pair[0] + 11*m//16, pair[1] + 37*m//16, step,
                                first + suffix*m, span, m * period, along, other)
            i0, i1, j0, j1 = box.indices()
            center = box.center_cell()
            assert box.inside(box.cell(*center))
            opposite = replace(box, origin=offset(offset(box.origin, 7, box.along), -5, box.across),
                               along=tuple(-n for n in box.along),
                               across=tuple(-n for n in box.across))
            choices = [center, *product((i0, i1), (j0, j1))]
            choices.extend((rng.randint(i0, i1), rng.randint(j0, j1)) for _ in range(16))
            for i, j in choices:
                u, v = box.cell(i, j)
                delta = offset((u, v), -1, opposite.origin)
                reverse_i = det(delta, opposite.across) // (box.period * box.divisor)
                reverse_j = exact(det(opposite.along, delta), box.divisor)
                assert opposite.cell(reverse_i, reverse_j) == (u, v)
                stats["reversed checks"] += 1
                xx = pair[0] + 11*m//16 + step*u
                yy = pair[1] + 37*m//16 + step*(low + 4*v)
                assert exact(norm(xx, yy) - first, m) % period == suffix
                stats["proposals"] += 1
                stats["in tile"] += box.inside((u, v))
            stats["centers"] += 1
    print("larger sections", dict(stats))


def arbitrary_rows():
    stats = Counter()
    for power in range(1, 6):
        modulus = 1 << power
        for a, b, c in product(range(modulus), repeat=3):
            residues = [0]
            for j in range(power):
                bit = 1 << j
                residues = [t for u in residues for t in (u, u + bit)
                            if ((a * t + b) * t + c) % (2 * bit) == 0]
            assert sorted(residues) == [t for t in range(modulus) if ((a * t + b)*t + c) % modulus == 0]
            if not (a % 2) and b % 2:
                assert residues == [root(a, b, c, modulus)]
                stats["permutations"] += 1
            stats["zero derivative"] += b == 0
            stats["empty"] += not residues
            stats["polynomials"] += 1
    print("general rows", dict(stats))


if __name__ == "__main__":
    odd_controls()
    arbitrary_rows()
    small_boxes()
    large_tiles()

