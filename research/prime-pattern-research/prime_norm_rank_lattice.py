"""Convex lifted leaves, disjoint progression checks and outward prime prices."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import ceil, gcd

from flint import fmpz

from pell import floor_sum
from prime_cube_compact import LOG_HI, LOG_LO
from prime_norm_sections_price import calendar


@lru_cache(None)
def prime(j):
    assert j >= 0
    return int(fmpz(31+24**2*j).is_prime())


def check_lines(points, direction, length, stats):
    """Project each contiguous lattice line and integrate the weights over levels."""
    dx, dy = direction
    assert gcd(dx, dy) == 1
    lines = defaultdict(list)
    indices = set()
    direct = 0
    for (x, y), (index, weight) in points.items():
        assert index not in indices and weight > 0
        indices.add(index)
        direct += weight*prime(index)
        lines[dx*y-dy*x].append((x, y))
    integrated = 0
    for line in lines.values():
        line.sort(key=lambda p: p[0]*dx+p[1]*dy)
        assert all((x+dx, y+dy) == nxt for (x, y), nxt in zip(line, line[1:]))
        entries = [points[p] for p in line]
        gaps = {b[0]-a[0] for a, b in zip(entries, entries[1:])}
        assert len(gaps) <= 1 and 0 not in gaps
        stats["negative steps"] += bool(gaps and min(gaps) < 0)
        stats["short points"] += len(line) if len(line) < length else 0
        for level in range(1, max(w for _, w in entries)+1):
            positions = [i for i, (_, weight) in enumerate(entries) if weight >= level]
            assert len(positions) == positions[-1]-positions[0]+1
            integrated += sum(prime(entries[i][0]) for i in positions)
            stats["long levels" if len(positions) >= length else "short levels"] += 1
    assert integrated == direct
    stats["points"] += len(points)
    stats["panels"] += 1


def small_panels():
    stats = Counter()
    for shear, (u, v), size in product(range(-3, 4), ((0, 0), (-7, 2), (4, -3)), range(1, 17)):
        points = {}
        for x in range(size+1):
            for y in range(size+1-x):
                a, b = x+shear*y+u, y+v
                points[a, b] = 8192+a+128*b, size+1+x-y
        assert len(points) == (size+1)*(size+2)//2
        assert len({y for _, y in points}) < len(points)
        for direction in ((1, 0), (shear, 1), (1-shear, -1)):
            check_lines(points, direction, 3, stats)
    for width in (1, 2):
        points = {(x, y): (x+2*y, 1) for x in range(width) for y in range(1 if width == 1 else 96)}
        before = stats["short points"]
        check_lines(points, (1, 0), 3, stats)
        assert stats["short points"]-before == len(points)
    # The lifted index is injective even though a floor itself may repeat.
    for offset in (-123, -1, 71):
        leaves = defaultdict(dict)
        for x in range(512):
            y, rem = divmod(offset-7*x, 19)
            leaves[rem < 11][x, y] = x, 1+rem
        for leaf in leaves.values():
            check_lines(leaf, (19, -7), 3, stats)
    assert all(stats[k] for k in ("long levels", "short levels", "negative steps"))
    print("small weighted panels", dict(stats), "distinct FLINT labels", prime.cache_info().currsize)


def triangles():
    stats = Counter()
    for a, b in ((2**20, 2**20+3), (2**21+5, 2**20+2), (1, 2**20), (11, 2**21+1)):
        for (width, height), (u, v), length in product(
                ((a, b), (b, a)), ((0, 0), (-19, 2), (7, -31)), (2, 5, 16, 127)):
            # In row y the right endpoint is u+floor(width*(v+height-y)/height).
            def count(rows):
                start = v+height+1-rows
                intercept = u*height + width*(v+height-start)
                return rows*(1-u)+floor_sum(rows, height, -width, intercept)

            total = count(height+1)
            assert total == (a*b+a+b+gcd(a, b))//2+1
            short_rows = min(height+1, ceil(F((length-1)*height, width)))
            short = count(short_rows)
            assert 0 <= short <= total
            if short_rows <= height:
                assert 1+width*short_rows//height >= length
            assert 1+width*(short_rows-1)//height < length
            # Standard simplex with lattice spacings 1/width and 1/height.
            delta = min(a, b)
            if delta**2 > (4*length*32)**2*2**7:
                assert 32*short <= total
                stats["thick"] += 1
            else:
                assert delta+1 <= 9*length*2**4*32
                stats["slices"] += 1
                stats["long edge fails"] += 32*short > total
    assert all(stats.values()) and stats["long edge fails"]
    print("large triangles", dict(stats))


def rounding():
    checks = 0
    for a, b, s in product(range(1, 6), range(5, 9), range(-3, 4)):
        # Columns (a,0), (s,b). The shortest dual vector has length 1/b.
        assert a <= b
        dual = [(F(i, a), F(j*a-i*s, a*b)) for i, j in product(range(-3, 4), repeat=2) if i or j]
        assert min(x*x+y*y for x, y in dual) == F(1, b*b)
        for i, j in product(range(-4, 5), repeat=2):
            x, y = F(9*i, 7)-F(1, 3), F(13*j, 7)+F(2, 5)
            v = round(y/b)
            u = round((x-v*s)/a)
            squared = (x-v*s-u*a)**2 + (y-v*b)**2
            assert 4*squared <= a*a+b*b <= 2*b*b
            checks += 1
    print("skew rounding checks", checks)


def physical():
    for name, bits, step_bits, rank, leaf_bits, concentration, constant in (
            ("guards", 114094290, 114094291, 120000, 1000000, 7000000, 69),
            ("high fiber", 55535463, 55535464, 60000, 96000, 500000, 68)):
        tail = F(step_bits, 27*(2**27-1))
        ratio = F("1.782")*27*LOG_HI*(1+1/(2*(27*LOG_LO)**2))/(1-tail)
        assert 2*ratio < constant
        # (9*2^800*r^4*2^12)^r, upper rounded per dimension.
        exponent = (4+800+4*rank.bit_length()+12)*rank
        slack = bits-exponent-leaf_bits-concentration
        assert slack >= 12
        bound = constant/(800*LOG_LO)+F(2, 2**12)
        assert bound < F(1, 8)
        print(name, "ratio, exception bits, slack, prime upper",
              float(ratio), exponent, slack, float(bound))
    calendar(F(1, 8))


def sensitivity():
    available = 114094290-1000000-7000000
    for rank in (1, 64, 1024, 8192, 60000):
        loss = 36 if rank <= 8192 else 20
        overhead = 4+4*rank.bit_length()+loss
        power = (available-loss)//rank-overhead
        assert (power+overhead)*rank+loss <= available < (power+1+overhead)*rank+loss
        upper = 69/(power*LOG_LO) + F(2, 2**loss)
        print("dimension, line exponent, prime upper", rank, power, float(upper))
        calendar(upper)


if __name__ == "__main__":
    small_panels()
    triangles()
    rounding()
    physical()
    sensitivity()
