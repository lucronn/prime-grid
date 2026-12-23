"""Least mirrored prime paths by monotone closure, for all 596 straight lines."""
from bisect import bisect_left, bisect_right
from collections import Counter
from csv import writer
from functools import cache
from itertools import pairwise
from pathlib import Path

from prime_thirteen_arcs_replay import FIRST, LIMIT, RADIUS, STEP, divisor
from prime_thirteen_directions import windows
from prime_thirteen_queens import prime_row

FOLDER = Path(__file__).parent
SAVED = FIRST, STEP
ZERO = (0,)*13


@cache
def choices(center):
    # Apart from 3, both primes must have the center's residue mod 6.
    # A left entry of 2 would have an even partner larger than 2.
    radius = min(center-2, LIMIT-center, RADIUS)
    count = radius//6
    flags = prime_row(center, count)
    values = [6*k for k in range(1, count+1) if flags[count-k] and flags[count+k]]
    if center-3 <= radius and not divisor(2*center-3):
        values.append(center-3)
    return tuple(sorted(values))


def domains(first=FIRST, step=STEP):
    return tuple(choices(first+i*step) for i in range(13))


def reflect(rows):
    return tuple(tuple(sorted(set(a).intersection(b))) for a,b in zip(rows, reversed(rows)))


def least(rows, inner=ZERO, middle=None):
    """Raise the smallest possible distances only when a constraint forces it."""
    path = []
    for options, lower in zip(rows, inner, strict=True):
        index = bisect_right(options, lower)
        if index == len(options):
            return None
        path.append(options[index])
    changed = True
    while changed:
        changed = False
        for i in range(1, 12):
            lower = (path[i-1]+path[i+1])//2+1
            if i == 6 and middle is not None:
                lower = max(lower, max(path[5], path[7])+middle)
            if path[i] >= lower:
                continue
            index = bisect_left(rows[i], lower)
            if index == len(rows[i]):
                return None
            path[i] = rows[i][index]
            changed = True
    return tuple(path)


def stack(rows, middle=None):
    current = ZERO
    layers = []
    while (current := least(rows, current, middle)) is not None:
        layers.append(current)
    return layers


def fixed(rows):
    return least(((0,), *rows[1:12], (0,)), (-1, *ZERO[1:12], -1))


def tie_count(rows, path, symmetric):
    """Enumerate tied fixed-end solutions above the proven pointwise minimum."""
    radius = max(path)
    last = 6 if symmetric else 12
    clipped = [tuple(d for d in row if minimum <= d <= radius)
               for row, minimum in zip(rows, path, strict=True)]
    clipped[12] = (0,)

    @cache
    def visit(i, u, v):
        if i == last:
            return int(not symmetric or v > u)
        options = clipped[i+1]
        stop = bisect_left(options, 2*v-u)
        return sum(visit(i+1, v, w) for w in options[:stop])
    return sum(visit(1, 0, v) for v in clipped[1])


def table(layers, first=FIRST, step=STEP):
    """Materialize paths in true left-to-right order and verify all primes."""
    lines = []
    for i in range(13):
        offsets = [layer[i] for layer in layers]
        assert all(a < b for a,b in pairwise([0]+offsets))
        center = first+i*step
        line = [center-d for d in reversed(offsets)] + [center] + [center+d for d in offsets]
        assert sum(line) == center*len(line)
        assert (not lines or lines[-1][-1] < line[0]) and 1 <= line[0] <= line[-1] <= LIMIT
        assert all(not divisor(value) for value in line)
        lines.append(line)
    for j, column in enumerate(zip(*lines)):
        gaps = [b-a for a,b in pairwise(column)]
        if j < len(layers):
            assert all(a < b for a,b in pairwise(gaps))
        elif j > len(layers):
            assert all(a > b for a,b in pairwise(gaps))
        else:
            assert set(gaps) == {step}
    return lines


def export(name, lines):
    k = len(lines[0])//2
    with (FOLDER/name).open("w", newline="") as dest:
        output = writer(dest, lineterminator="\n")
        output.writerow([f"left_{i}" for i in range(k, 0, -1)] + ["center"] +
                        [f"right_{i}" for i in range(1,k+1)])
        output.writerows(lines)


def saved():
    rows = domains()
    layers = stack(rows)
    for label, values in (("ordinary", layers), ("middle", stack(rows, 0)),
                          ("strict middle", stack(rows, 1)), ("reflected", stack(reflect(rows)))):
        print(label, len(values), list(map(max, values)))
    for family in rows, reflect(rows):
        radii = list(map(max, zip(*family)))
        print("Unrestricted gaps", len(radii), radii[:6])
    print("Available per row", list(map(len,rows)))
    print("Common distances for reflected pairs", reflect(rows)[:6])
    for j, layer in enumerate(layers[:6], 1):
        print("Layer", j, layer)
    lines = table(layers)
    export("prime_thirteen_bows.csv", [row[len(layers)-6:len(layers)+7] for row in lines])
    return layers


def summary(name, scores, largest=False):
    best = (max if largest else min)(scores.values())
    winners = sorted(key for key, value in scores.items() if value == best)
    print(name, "feasible", len(scores), "best", best, winners)
    if SAVED in scores:
        target = scores[SAVED]
        better = sum((x > target if largest else x < target) for x in scores.values())
        print("Saved", target, "better", better, "tied", list(scores.values()).count(target))
    return winners


def census():
    fastened, symmetric, six, capacity = {}, {}, {}, {}
    for key in windows():
        rows = domains(*key)
        if path := fixed(rows):
            fastened[key] = max(path)
        if path := fixed(reflect(rows)):
            assert path == path[::-1]
            symmetric[key] = max(path)
        layers = stack(rows)
        capacity[key] = len(layers)
        if len(layers) >= 6:
            six[key] = max(layers[5])
    assert len(capacity) == 596 and choices.cache_info().currsize == 6524
    for name, scores, mirror in (("Fixed", fastened, False), ("Both axes", symmetric, True)):
        for key in summary(name, scores) + ([SAVED] if SAVED in scores else []):
            rows = domains(*key)
            if mirror:
                rows = reflect(rows)
            path = fixed(rows)
            print(key, path, "ties", tie_count(rows, path, mirror))
            for i, d in enumerate(path):
                p = key[0]+i*key[1]
                assert not any(divisor(v) for v in {p-d,p,p+d})
    for key in summary("Six", six):
        table(stack(domains(*key))[:6], *key)
    print("First seven", sorted((radius,key) for key,radius in six.items())[:7])
    for key in summary("Capacity", capacity, largest=True):
        table(stack(domains(*key)), *key)
    print("Capacity histogram", sorted(Counter(capacity.values()).items()))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    saved()
    census()
