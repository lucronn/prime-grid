"""Compare uniform spacing in integer values with uniform spacing in the prime list."""
from argparse import ArgumentParser
from bisect import bisect_left, bisect_right
from collections import Counter
from csv import DictReader, writer
from fractions import Fraction
from itertools import combinations
from pathlib import Path
from struct import pack
from subprocess import check_output, run
from tempfile import TemporaryDirectory
from time import monotonic

import numpy as np

from prime_thirteen import GAP, RESIDUES, SIZE, START, prime_grid

HERE = Path(__file__).resolve().parent
CSV = HERE / "prime_thirteen.csv"
SAVED = START, GAP
COUNT = 28_191_098
PAIRS = tuple(combinations(range(13), 2))


def expand():
    lines = []
    with CSV.open() as stream:
        for row in DictReader(stream):
            length, first, step, last = map(int, row.values())
            assert first+(length-1)*step == last and last <= SIZE
            lines.extend((first+j*step, step) for j in range(length-12))
    assert len(lines) == len(set(lines)) == 596
    return lines


def prime_list(raw):
    """Restore the small primes and expand the verified viewer bitmap in strips."""
    primes = np.empty(COUNT, dtype=np.int32)
    primes[:6] = [2, 3, 5, 7, 11, 13]
    seen = 6
    for k in range(0, len(raw), 128):
        r, c = np.nonzero(np.unpackbits(raw[k:k+128], axis=1, bitorder="little"))
        primes[seen:seen+len(r)] = GAP*(k+r)+RESIDUES[c]
        seen += len(r)
    assert seen == COUNT and primes[-1] <= SIZE
    return primes


def ranks(primes, values):
    positions = primes.searchsorted(values)
    assert np.array_equal(primes[positions], values)
    return tuple(map(int, positions+1))


def limits(values, indices, radius, primes):
    if primes is None:
        return ([max(1, y-radius) for y in indices], [min(COUNT, y+radius) for y in indices])
    left = primes.searchsorted(values-radius)+1
    right = primes.searchsorted(values+radius, side="right")
    return list(map(int, left)), list(map(int, right))


def slopes(left, right):
    """Exact integer slope bounds and two witnessing pairs, row numbers from zero."""
    lower = max((1, -1, -1), max(((left[j]-right[i]+j-i-1)//(j-i), i, j) for i, j in PAIRS))
    upper = min(((right[j]-left[i])//(j-i), i, j) for i, j in PAIRS)
    return lower, upper


def starts(left, right, step):
    return (max(y-i*step for i, y in enumerate(left)), min(y-i*step for i, y in enumerate(right)))


def independent(left, right):
    """Count solutions up to two by minimizing convex separation over integer slopes."""
    def separation(step):
        low, high = starts(left, right, step)
        return low-high

    lo, hi = 1, (COUNT-1)//12
    while lo < hi:
        mid = (lo+hi)//2
        if separation(mid) <= separation(mid+1):
            hi = mid
        else:
            lo = mid+1
    if separation(lo) > 0:
        return 0
    if separation(lo) < 0 or (lo > 1 and separation(lo-1) <= 0) or separation(lo+1) <= 0:
        return 2
    return 1


def fit(values, indices, primes=None):
    """Minimum maximum movement in rank (primes=None) or integer value."""
    bad = -1
    good = int(values[-1]-values[0]) if primes is not None else indices[-1]-indices[0]
    while good-bad > 1:
        mid = (good+bad)//2
        low, high = slopes(*limits(values, indices, mid, primes))
        if low[0] <= high[0]:
            good = mid
        else:
            bad = mid
    left, right = limits(values, indices, good, primes)
    low, high = slopes(left, right)
    assert low[0] <= high[0]
    at, last = starts(left, right, low[0])
    unique = at == last and low[0] == high[0]
    chosen = tuple(at+i*low[0] for i in range(13))
    assert all(a <= t <= b for a, t, b in zip(left, chosen, right, strict=True))
    for radius in (good, bad):
        if radius < 0:
            continue
        if primes is None:
            lower = [max(1, y-radius) for y in indices]
            upper = [min(COUNT, y+radius) for y in indices]
        else:
            lower = [1+bisect_left(primes, int(v)-radius) for v in values]
            upper = [bisect_right(primes, int(v)+radius) for v in values]
        if radius == good:
            assert (lower, upper) == (left, right)
            assert independent(lower, upper) == (1 if unique else 2)
        else:
            assert not independent(lower, upper)
    return good, chosen, unique


def report_saved(values, indices, primes, by_rank, by_value):
    print("Saved ranks", indices, "steps", list(np.diff(indices).tolist()))
    for unit, (bound, chosen, unique) in zip(("rank", "value"), (by_rank, by_value), strict=True):
        assert unique
        left, right = limits(values, indices, bound, None if unit == "rank" else primes)
        low, high = slopes(left, right)
        print(unit, "minimum", bound, "slope bounds", low, high)
        for step in range(low[0], high[0]+1):
            first, last = starts(left, right, step)
            print("Step", step, "start range", first, last)
        placed = primes[np.asarray(chosen)-1]
        print("Fitted ranks", chosen, "new values", placed.tolist())
        print("Changes", (chosen-np.asarray(indices)).tolist(), (placed-values).tolist())
        forced = forcing_subsets(values, indices, bound, None if unit == "rank" else primes)
        assert forced == [(9, 10, 13)]
        print("Forcing subsets", unit, forced)


def forcing_subsets(values, indices, radius, primes):
    """Leave unconstrained rows anywhere on the grid. Require the same radius and unique line."""
    tight = limits(values, indices, radius, primes)
    smaller = limits(values, indices, radius-1, primes)
    forced = []
    for size in (1, 2, 3):
        for subset in combinations(range(13), size):
            def restrict(intervals):
                low, high = intervals
                return ([low[i] if i in subset else 1 for i in range(13)],
                        [high[i] if i in subset else COUNT for i in range(13)])

            lower, upper = restrict(tight)
            a, b = slopes(lower, upper)
            if a[0] != b[0]:
                continue
            first, last = starts(lower, upper, a[0])
            if first == last and not independent(*restrict(smaller)):
                assert independent(lower, upper) == 1
                forced.append(tuple(i+1 for i in subset))
    return forced


def tradeoff(values, indices, primes):
    """Each pair of fitted endpoints specifies at most one integer rank line."""
    def shortlist(rows):
        first, last = rows[0], rows[-1]
        found = {}
        for a in range(indices[first]-26, indices[first]+27):
            for b in range(indices[last]-26, indices[last]+27):
                step, rem = divmod(b-a, last-first)
                if rem:
                    continue
                intercept = a-first*step
                distance = max(abs(intercept+i*step-indices[i]) for i in rows)
                if distance > 26:
                    continue
                value = max(abs(int(primes[intercept+i*step-1])-int(values[i])) for i in rows)
                found[intercept, step] = distance, value
        return found

    full = shortlist(range(13))
    short = shortlist([8, 9, 12])
    print("Lines within rank radius 26", len(full), "or on the triple", len(short))
    for radius, expected in enumerate([498, 456, 444, 434, 426], 22):
        for candidates in (full, short):
            error = min(v for d, v in candidates.values() if d <= radius)
            opts = sorted(k for k, (d, v) in candidates.items() if d <= radius and v == error)
            assert error == expected and len(opts) == 1 and full[opts[0]] == (radius, error)
            print(radius, "full" if candidates is full else "triple", error, opts,
                  "center shifts", [a+6*b-indices[6] for a, b in opts])
        left, right = limits(values, indices, radius, None)
        lo, hi = slopes(left, right)
        count = 0
        for b in range(lo[0], hi[0]+1):
            a, z = starts(left, right, b)
            count += z-a+1
            assert all((x, b) in full for x in range(a, z+1))
        assert count == sum(d <= radius for d, v in full.values())
    for radius in (425, 426):
        left, right = limits(values, indices, radius, primes)
        print("Value limit", radius, [(i+1, left[i], right[i]) for i in (8, 9, 12)])


def unchanged(table):
    """Count lines of positive integer slope through three or more original rank points."""
    counts = Counter()
    for key, (indices, _, _) in table.items():
        through = Counter()
        for i, j in PAIRS:
            b, rem = divmod(indices[j]-indices[i], j-i)
            a = indices[i]-b*i
            if not rem and 1 <= a and a+12*b <= COUNT:
                through[a, b] += 1
        multis = []
        for (a, b), pairs in through.items():
            if pairs > 1:
                exact = tuple(i+1 for i, y in enumerate(indices) if y == a+b*i)
                assert 2*pairs == len(exact)*(len(exact)-1)
                multis.append((exact, a, b))
        top = max((len(x[0]) for x in multis), default=2)
        counts[top] += 1
        assert through
        collinear = []
        for i, j, k in combinations(range(13), 3):
            if (indices[k]-indices[j])*(j-i) != (indices[j]-indices[i])*(k-j):
                continue
            b, rem = divmod(indices[k]-indices[i], k-i)
            if not rem and indices[k]-k*b >= 1 and indices[k]+(12-k)*b <= COUNT:
                collinear.append((i+1, j+1, k+1))
        assert sorted(collinear) == sorted(triple for rows, *_ in multis for triple in combinations(rows, 3))
        if key == SAVED or top >= 4:
            print("Retain", key, multis)
    print("Maximum retained rows", counts)
    assert counts == {2: 582, 3: 14}


def controls(table, primes):
    center = START+6*GAP
    lo, hi = primes.searchsorted(np.array([center-GAP//2, center+GAP//2], dtype=primes.dtype))
    targets = primes[lo:hi, None]+GAP*np.arange(-6, 7, dtype=primes.dtype)
    before = primes.searchsorted(targets)-1
    take_left = targets-primes[before] <= primes[before+1]-targets
    selected = before+1-take_left
    nearby = []
    for row in selected:
        indices = tuple(map(int, row+1))
        values = primes[row]
        assert all(low < high for low, high in zip(indices, indices[1:]))
        by_rank = fit(values, indices)
        by_value = fit(values, indices, primes)
        if values[6] == center:
            assert (indices, by_rank, by_value) == table[SAVED]
            continue
        nearby.append((indices, by_rank, by_value))
    assert len(nearby) == hi-lo-1
    for name, panel in [("Known windows", list(table.values())), ("Other nearby centers", nearby)]:
        stats = Counter()
        for indices, by_rank, by_value in panel:
            stats["rank <= 22"] += by_rank[0] <= 22
            stats["value <= 426"] += by_value[0] <= 426
            stats["both <="] += by_rank[0] <= 22 and by_value[0] <= 426
            stats["both <"] += by_rank[0] < 22 and by_value[0] < 426
            if by_rank[2] and by_value[2]:
                stats["unique"] += 1
                preserved = by_rank[1][6] == by_value[1][6] == indices[6]
                stats["preserve middle"] += preserved
                stats["preserve and both <="] += preserved and by_rank[0] <= 22 and by_value[0] <= 426
        print(name, len(panel), stats)


def exact_sublines(a, d, indices):
    """Maximal subprogressions, grouped by stride within a thirteen-term window."""
    hits = []
    for step in range(1, 7):
        for i in range(13-2*step):
            delta = indices[i+step]-indices[i]
            if i >= step and indices[i]-indices[i-step] == delta:
                continue
            length = 2
            while i+length*step < 13 and indices[i+length*step] == indices[i]+length*delta:
                length += 1
            if length >= 3:
                hits.append((step, length, a+i*d, step*d, indices[i], delta))
    return hits


def study(primes, lines):
    table = {}
    hits = []
    for a, d in lines:
        values = a+np.arange(13, dtype=primes.dtype)*d
        indices = ranks(primes, values)
        by_rank = fit(values, indices)
        by_value = fit(values, indices, primes)
        sub = exact_sublines(a, d, indices)
        if (a, d) == SAVED:
            report_saved(values, indices, primes, by_rank, by_value)
            tradeoff(values, indices, primes)
            print("Exact sublines on saved line", sub)
        hits.extend((a, d, *hit) for hit in sub)
        # Check every evenly spaced triple independently, including skipped rows.
        triples = [(i, j, k) for i, j, k in combinations(range(13), 3)
                   if i+k == 2*j and indices[i]+indices[k] == 2*indices[j]]
        assert len(triples) == sum(h[1]-2 for h in sub)
        table[a, d] = indices, by_rank, by_value
    print("Triple counts, (row step, length)", Counter(h[2:4] for h in hits))
    assert len({h[:2] for h in hits}) == len(hits) == 6
    assert all(h[2:4] == (1, 3) for h in hits)
    print("Exact sublines", hits[:30])
    for name, field in [("rank", 1), ("value", 2)]:
        for relative in (False, True):
            scores = {}
            for key, row in table.items():
                span = row[0][-1]-row[0][0] if field == 1 else 12*key[1]
                scores[key] = Fraction(row[field][0], span) if relative else row[field][0]
            ref = scores[SAVED]
            print(name, "relative" if relative else "absolute", ref,
                  "better", sum(x < ref for x in scores.values()),
                  "tied", sum(x == ref for x in scores.values()),
                  "top", sorted((v, k) for k, v in scores.items())[:4])
    return table


def scan(folder, suffix, data=None):
    start = monotonic()
    program = Path(__file__).stem+suffix
    binary = folder/program
    run(["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
         HERE/(program+".cpp"), "-o", binary], check=True)
    output = check_output([binary], input=data, cwd=HERE)
    print(program, "compile and scan seconds", round(monotonic()-start, 3))
    for line in output.splitlines():
        tag, *items = line.split()
        yield tag.decode(), tuple(map(int, items))


def compare(folder, raw, table):
    primary = []
    for kind, row in scan(folder, "", pack("<I", len(raw))+raw.tobytes()):
        if kind == "S":
            tested, _, _, _, equal = row
            print("Row quartets, retained, largest m, prime quartets checked, equal", row)
            assert tested == sum(len(raw)-3*m for m in range(1, (len(raw)-1)//3+1))
            assert equal == sum(r[2]-3 for r in primary)
        else:
            assert kind == "Q"
            primary.append(row)
    assert len(primary) == len(set(primary)) == 549 and all(r[2] == 4 for r in primary)
    print("Maximal by length", Counter(q[2] for q in primary))
    print("Fixed-step runs", [q for q in primary if q[1] == 1][:12])
    print("Largest stride", max(primary, key=lambda q: q[1]))
    print("Longest", sorted(primary, key=lambda q: (-q[2], q[0]))[:6])
    fixed, windows = [], []
    for kind, row in scan(folder, "_check"):
        if kind == "W":
            a, d, *indices = row
            assert tuple(indices) == table[a, d][0]
            windows.append((a, d))
        elif kind == "R":
            first, length, rank, stride = row
            fixed.append((first, 1, length, rank, stride))
        else:
            assert kind == "N" and row == (COUNT,)
    assert windows == list(table) and fixed == [r for r in primary if r[1] == 1] and len(fixed) == 76
    print("Independent fixed step", len(fixed), "windows", len(windows))
    replay = []
    for kind, row in scan(folder, "_replay"):
        if kind == "Q":
            replay.append(row)
        else:
            assert kind == "N" and row == (COUNT,)
    assert replay == sorted(primary)
    print("Independent all steps", len(replay))
    return primary


def main():
    parser = ArgumentParser()
    parser.add_argument("--export", action="store_true")
    args = parser.parse_args()
    _, raw = prime_grid(1, SIZE)
    primes = prime_list(raw)
    table = study(primes, expand())
    unchanged(table)
    controls(table, primes)
    with TemporaryDirectory() as directory:
        runs = compare(Path(directory), raw, table)
    for a, m, length, rank, stride in runs:
        numbers = a+np.arange(length, dtype=primes.dtype)*(m*GAP)
        assert ranks(primes, numbers) == tuple(range(rank, rank+stride*length, stride))
        for i in [-1, length]:
            expected = rank+i*stride
            assert not 1 <= expected <= COUNT or primes[expected-1] != a+i*m*GAP
    if args.export:
        with (HERE/"prime_thirteen_ranks.csv").open("w") as out:
            data = writer(out, lineterminator="\n")
            data.writerow(["first", "value_step", "length", "first_rank", "rank_step"])
            for a, m, length, rank, stride in sorted(runs):
                data.writerow([a, m*GAP, length, rank, stride])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    main()
