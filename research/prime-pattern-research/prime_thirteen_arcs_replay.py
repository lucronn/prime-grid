"""Compare both complete searches. Check row overlaps, extensions and order."""
from collections import Counter, defaultdict
from csv import writer
from itertools import combinations
from math import gcd, isqrt
from pathlib import Path
from subprocess import check_output
from sys import argv
from typing import NamedTuple

FIRST, STEP, RADIUS = 14_933_623, 30_030, 15_014
CENTER = FIRST+6*STEP
ROWS = range(-6, 7)
LIMIT = 536_838_145


def divisor(n):
    if n < 2:
        return 1
    return next((d for d in range(2, isqrt(n)+1) if n%d == 0), 0)


class Arc(NamedTuple):
    a: int
    b: int
    c: int

    def shift(self, t):
        return (self.a*t+self.b)*t+self.c

    def at(self, t):
        return CENTER+STEP*t+self.shift(t)

    def radius(self):
        return max(abs(self.shift(t)) for t in ROWS)

    def side(self):
        if all(self.shift(i) > 0 for i in ROWS):
            return "right"
        if all(self.shift(i) < 0 for i in ROWS):
            return "left"
        return "mixed"

    def extends(self, direction, radius):
        t = 7*direction
        while 1 <= self.at(t) <= LIMIT and not divisor(self.at(t)) and abs(self.shift(t)) <= radius:
            t += direction
        return abs(t)-7

    def blocks(self, p):
        # For p odd a quadratic without roots has nonsquare discriminant.
        a, b, c = self.a, self.b+STEP, self.c+CENTER
        roots = [r for r in range(p) if self.at(r)%p == 0]
        if p > 2:
            if a%p:
                disc = b*b-4*a*c
                assert (not roots) == (pow(disc, (p-1)//2, p) == p-1)
            else:
                assert (not roots) == (b%p == 0 and c%p != 0)
        return roots


ORIGINAL = Arc(0, 0, 0)


def collect(binary, *args):
    result = check_output([binary, *args], text=True)
    curves = [Arc(*map(int, row.split()[1:])) for row in result.splitlines()
              if row.startswith("Curve ")]
    assert len(curves) == len(set(curves)) == 40
    return sorted(curves, key=lambda path: (path.radius(), path))


def ordered(left, right, continuous):
    diff = Arc(*(y-x for x, y in zip(left, right)))
    if min(diff.shift(t) for t in ROWS) <= 0:
        return False
    if continuous and diff.a > 0 and abs(diff.b) < 12*diff.a:
        return 4*diff.a*diff.c > diff.b**2
    return True


def layout(curves, continuous):
    # Any chain through the original can use only the one-sided paths.
    # Try all 2^13 subsets in descending cardinality.
    choices = sorted([arc for arc in curves if arc.side() != "mixed"]+[ORIGINAL],
                     key=lambda arc: arc.c)
    for size in range(len(choices), 0, -1):
        hits = []
        for group in combinations(choices, size):
            if ORIGINAL in group and all(ordered(x,y,continuous) for x,y in zip(group, group[1:])):
                hits.append(group)
        if hits:
            return hits


def check_extensions(arc):
    assert arc.a and 0 < arc.radius() <= RADIUS
    assert all(arc.shift(t) and divisor(arc.at(t)) == 0 for t in ROWS)
    assert all(not arc.blocks(p) for p in (2, 3, 5, 7, 11, 13))
    counts = []
    for radius in (RADIUS, LIMIT*2):
        left, right = (arc.extends(sign, radius) for sign in (-1, 1))
        terms = [arc.at(t) for t in range(-6-left, 7+right)]
        assert sorted(set(terms)) == terms
        gaps = [b-a for a,b in zip(terms, terms[1:])]
        assert all(v-u == 2*arc.a for u,v in zip(gaps, gaps[1:]))
        counts.append((left, right))
    return tuple(counts)


def other_examples():
    # Check the first composite neighbors on the two strict-grid winners and
    # the nearest saved-line curves with two anchors and no strip restriction.
    for a, d, u, v, h in [(4943,60060,1,5,-60), (123330791,1621620,1,13,-18688),
                          (FIRST,STEP,5,9,116004), (FIRST,STEP,1,2,138218)]:
        def value(i):
            return a+(i-1)*d+h*(i-u)*(i-v)

        terms = {value(i) for i in range(1,14)}
        assert len(terms) == 13 and all(not divisor(n) for n in terms)
        ends = []
        for i, direction in ((0,-1), (14,1)):
            while 1 <= value(i) <= LIMIT and not divisor(value(i)) and value(i) not in terms:
                terms.add(value(i))
                i += direction
            ends.append((i, value(i), divisor(value(i))))
        print("Other example", a, h, "terms", len(terms), "breaks", ends)


def local_anchors(first, step):
    """Find the smallest coefficient avoiding all prime divisors of the step."""
    worst = 0
    for u, v in combinations(range(1, 14), 2):
        for h in (sign*k for k in range(1, 55) for sign in (1, -1)):
            offsets = [h*(i-u)*(i-v) for i in range(1, 14)]
            assert 2*max(map(abs, offsets)) < step
            values = [first+i*step+x for i, x in enumerate(offsets)]
            if all(1 < n <= LIMIT and gcd(n, step) == 1 for n in values):
                worst = max(worst, abs(h))
                break
        else:
            raise AssertionError((first, u, v))
    return worst


def main(one, two):
    paths = collect(one)
    assert paths == collect(two, "--free")
    histogram = Counter((arc.side(), arc.a > 0) for arc in paths)
    print("By side and positive curvature", histogram)
    all_sites = defaultdict(list)
    runs = {}
    for index, arc in enumerate(paths, 1):
        runs[arc] = check_extensions(arc)
        for t in ROWS:
            all_sites[arc.at(t)].append(index)
    print("Distinct", len(all_sites), "shared", {n:v for n,v in all_sites.items() if len(v)>1})
    same = [arc for arc in paths if arc.side() != "mixed"]
    print("Among", len(same), "one-sided curves, unique sites",
          len({arc.at(t) for arc in same for t in ROWS}))
    for continuous in (False, True):
        hits = layout(paths, continuous)
        print("Continuous", continuous, "width", len(hits[0]), "ties", len(hits),
              "first", [([ORIGINAL]+paths).index(x) for x in hits[0]])
    for j, label in enumerate(("Strip", "Unlimited")):
        longest = max(sum(counts[j]) for counts in runs.values())
        print(label, "extended lengths", Counter(13+sum(x[j]) for x in runs.values()))
        for i, arc in enumerate(paths, 1):
            left, right = runs[arc][j]
            if i != 1 and left+right != longest:
                continue
            print(i, arc, "radius", arc.radius(), "extension", left, right, "breaks",
                  [(arc.at(t), divisor(arc.at(t))) for t in (-7-left,7+right)])
    for arc in (paths[0], next(x for x in paths if x.side() == "right"),
                next(x for x in paths if x.side() == "left")):
        print("Nearest", arc, "first local roots",
              [(p,arc.blocks(p)) for p in (17,19,23,29,31)],
              "adjacent", [(arc.at(t),divisor(arc.at(t))) for t in (-7,7)])
    other_examples()
    assert local_anchors(FIRST, STEP) == 36
    assert local_anchors(4943, 60060) == 30
    assert local_anchors(123330791, 1621620) == 54
    assert [arc for arc in paths if abs(arc.a) == 1] == [Arc(1, -995, -8780)]
    for index, bound in ((0, 23), (24, 41)):
        assert all(not paths[index].blocks(p) for p in range(2, bound+1) if not divisor(p))
    with Path(__file__).with_suffix(".csv").open("w", newline="") as out:
        table = writer(out, lineterminator="\n")
        table.writerow(["id","h","s","c","radius","side","before_in_strip","after_in_strip",
                        "before","after",*[f"row{i}" for i in range(1,14)]])
        for i, arc in enumerate(paths, 1):
            narrow, wide = runs[arc]
            table.writerow([i,*arc,arc.radius(),arc.side(),*narrow,*wide,*map(arc.at,ROWS)])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main(*argv[1:])
