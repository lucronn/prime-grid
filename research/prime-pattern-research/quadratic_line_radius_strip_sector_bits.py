"""Check dyadic projection classes and angular cells for incomplete window starts."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from math import isqrt

from quadratic_line_radius_strip_annulus import ceil_div, determinant
from quadratic_line_radius_strip_octant import population


def roots():
    stats = Counter()
    for level in range(1, 13):
        modulus = 1 << level
        period = 1 << ((level+1)//2)
        classes = defaultdict(list)
        for z in range(modulus):
            classes[z*z % modulus].append(z)
        for value in range(modulus):
            solutions = classes.get(value, ())
            stats["targets"] += 1
            if solutions:
                initial = solutions[0]
                assert all((s-initial) % period == 0 or (s+initial) % period == 0
                           for s in solutions)
                stats["needs second sign"] += len({s % period for s in solutions}) > 1
                stats["more than four roots"] += len(solutions) > 4
    assert stats["needs second sign"] and stats["more than four roots"]
    print("Root checks", dict(stats))


def positive_points(labels):
    modulus = labels.step
    radius = isqrt(labels[-1])
    lookup = defaultdict(list)
    for y in range(1, radius+1):
        lookup[y*y % modulus].append(y)
    result = [[] for _ in labels]
    for x in range(1, radius+1):
        for y in lookup.get((labels[0]-x*x) % modulus, ()):
            if y >= x:
                break
            value = x*x+y*y
            if value in labels:
                result[(value-labels[0])//modulus].append((x, y))
    return result


def check_cells(a, P, totals):
    D, W, labels = population(a, P)
    points = positive_points(labels)
    totals["labels"] += len(labels)
    totals["points"] += sum(map(len, points))
    for k in (1, 2, 4):
        sectors = ceil_div(D+24*(k-1), W)
        starts = len(labels)-k+1
        items = [[((x % W, y % W, sectors*y//x), x, y) for x, y in row]
                 for row in points]
        for count in (2, 4, 8):
            stride = 1
            while 192*(count-1)*stride <= D:
                assert 24*(count-1)*stride*8 <= D
                for block in range(0, starts, stride*count):
                    for low in range(min(stride, starts-block)):
                        first = block+low
                        last = min(block+stride*count, starts)
                        options = range(first, last, stride)
                        seen = {}
                        totals["classes"] += 1
                        totals["partial"] += len(options) < count
                        lo, hi = labels[first], labels[options[-1]+k-1]
                        # Upper bound on the scaled box ratio for every slope.
                        assert 8*((hi-lo)*sectors**2+hi) <= 3*(W*sectors)**3
                        for start in options:
                            for row in items[start:start+k]:
                                for key, x, y in row:
                                    if key not in seen:
                                        seen[key] = [(x, y), None, 1]
                                        continue
                                    old = seen[key]
                                    old[2] += 1
                                    dx, dy = x-old[0][0], y-old[0][1]
                                    if dx or dy:
                                        if old[1] is None:
                                            old[1] = (dx, dy)
                                        else:
                                            assert determinant(old[1], (dx, dy)) == 0
                                        totals["distinct returns"] += 1
                        for _, _, occurrences in seen.values():
                            assert max(0, occurrences-4*k)**2 <= 16*k*k*len(options)
                        totals["occupied"] += len(seen)
                        totals["repeated"] += sum(cell[-1] > 1 for cell in seen.values())
                stride *= 2


def numerical():
    for hidden in (256, 264):
        count = 2**hidden
        one = F(2**16*(4+4*isqrt(count)), count)
        edge = F(127, 2**150)
        assert 110_730_928+8 < 110_730_937
        assert 110_730_928+150 < 172_105_339-1
        for advice in (29, 32):
            shared = one*2**(67+advice)+edge
            separate = 127*one*2**(67+advice)+edge
            assert shared < F(1, 100)
            assert (separate < F(1, 100)) == (hidden == 264 or advice == 29)
            print("Hidden, advice, fixed budgets, adaptive private bound",
                  hidden, advice, float(shared), float(separate))
    assert 320*10**9*8*365*86400 < 2**67


if __name__ == "__main__":
    numerical()
    roots()
    overall = Counter()
    for wheel in (1, 7, 35):
        check_cells(7, wheel, overall)
    print("Actual geometry", dict(overall))
    assert overall["partial"] and overall["repeated"]
