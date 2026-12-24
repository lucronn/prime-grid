"""Exact cost at fixed recall for every mixture of single quantile bands."""

from argparse import ArgumentParser
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path
from time import process_time

import numpy as np

from prime_thirteen_four_fresh import prepare
from prime_thirteen_four_rank import euler
from prime_thirteen_four_thresholds import optimum, vertices


RECALL = (F(1, 10), F(1, 2), F(1548370, 1937681), F(9, 10))
PRIMES = "25d6f56da399270d47e7ce3372947a6cd50b14af2de354f83d434a79c51fc8ac"


def ends(curve):
    # Convert the exact prefix vertices to Python integers before cross products.
    x, den, hits = curve
    unique = np.r_[True, x[:-1]*den[1:] != x[1:]*den[:-1]]
    return list(zip(x[unique].tolist(), den[unique].tolist(), hits[unique].tolist(), strict=True))


def point(i, j):
    x, d, a = i
    y, e, b = j
    return F(y, e)-F(x, d), F(b, e)-F(a, d), F(x, d), F(y, e)


def support(points, slope):
    """Find the interval maximizing hits minus slope times width in one forward scan."""
    a, b = slope.numerator, slope.denominator
    lowest, divisor, start = 0, 1, points[0]
    best, scale = 0, 1
    pair = start, start
    for p in points:
        x, d, h = p
        score = b*h-a*x
        diff = score*divisor-lowest*d
        if diff*scale > best*d*divisor:
            best, scale = diff, d*divisor
            pair = start, p
        if diff < 0:
            lowest, divisor, start = score, d, p
    width, hits, left, right = point(*pair)
    assert hits-slope*width == F(best, scale*b)
    return width, hits, left, right


def verify_bound(points, slope, intercept):
    """Scan backwards and check every left endpoint against its best right endpoint."""
    a, b = slope.numerator, slope.denominator
    x, d, h = points[-1]
    best, divisor = b*h-a*x, d
    for x, d, h in reversed(points):
        value = b*h-a*x
        if value*divisor > best*d:
            best, divisor = value, d
        assert ((best*d-value*divisor)*intercept.denominator
                <= intercept.numerator*b*divisor*d)


def solve(points, rank, size, recall):
    target = recall*len(rank)
    left = point(points[0], points[0])
    right = point(points[0], points[-1])
    while True:
        assert left[1] < target <= right[1] and left[0] < right[0]
        slope = (right[1]-left[1])/(right[0]-left[0])
        intercept = left[1]-slope*left[0]
        best = support(points, slope)
        if best[1]-slope*best[0] <= intercept:
            verify_bound(points, slope, intercept)
            break
        if best[1] < target:
            left = best
        else:
            right = best

    def prefix(q):
        total = np.clip(q.numerator*size-q.denominator*rank, 0, q.denominator).sum()
        return F(int(total), q.denominator)

    for width, hits, start, end in (left, right):
        assert 0 <= start <= end <= 1
        assert end-start == width and prefix(end)-prefix(start) == hits
    w = (target-left[1])/(right[1]-left[1])
    cost = left[0]*(1-w)+right[0]*w
    assert 0 <= w <= 1 and 0 < cost <= recall and slope*cost+intercept == target
    return cost, left[2:], right[2:], w


def small():
    tests = 0
    for pattern in product((0, 1), repeat=5):
        if not any(pattern):
            continue
        rank = np.array([0, 1, 0, 1, 2])[np.array(pattern, dtype=bool)]
        size = np.array([2, 2, 3, 3, 3])[np.array(pattern, dtype=bool)]
        points = ends(vertices(rank, size))
        # Exhaust every endpoint, including changes at positions of nonprimes.
        corners = []
        for x in (F(0), F(1, 3), F(1, 2), F(2, 3), F(1)):
            hits = sum(min(F(1), max(F(0), int(s)*x-int(r)))
                       for r, s in zip(rank, size, strict=True))
            corners.append((x.numerator, x.denominator, int(hits*x.denominator)))
        options = [point(i, j)[:2] for i, j in combinations(corners, 2)]+[(F(0), F(0))]
        for recall in RECALL:
            target = recall*len(rank)
            exact = min(a+(b-a)*(target-c)/(d-c) for (a, c), (b, d) in product(options, repeat=2)
                        if c < target <= d)
            assert solve(points, rank, size, recall)[0] == exact
            tests += 1
    print("Exhaustive mixture checks", tests, flush=True)


def run(path):
    small()
    z, rank, size = prepare(path, ranks_only=True)
    labels = np.fromiter((euler(v, 4) for v in memoryview(z)), count=len(z), dtype=bool)
    assert sha256(z[labels]).hexdigest() == PRIMES
    rank, size = rank[labels], size[labels]
    assert (rank < size//10).sum() == 4379
    start = process_time()
    data = {"forward": (rank, size), "reverse": (size-1-rank, size)}
    curves = {key: vertices(*values) for key, values in data.items()}
    points = ends(curves["forward"])
    print("Verified positives, endpoints, nonempty bands", len(rank), len(points), len(points)*(len(points)-1)//2)
    for recall in RECALL:
        prefix = optimum(data, curves, recall)[0]
        cost, left, right, weight = solve(points, rank, size, recall)
        assert cost <= prefix
        print("Recall, minimum fraction, prefix and band savings %",
              recall, cost, float(100*(1-prefix/recall)), float(100*(1-cost/recall)))
        print("Left band, right band, right weight", *left, *right, weight, flush=True)
    print("Optimization CPU", process_time()-start)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable label and optimality checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("live", type=Path)
    run(parser.parse_args().live)
