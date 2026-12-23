"""Check how many original positions can still be known when three sums agree."""

from collections import Counter, defaultdict
from itertools import chain, combinations
from math import isqrt
from pathlib import Path
from subprocess import PIPE, run
from sys import argv

from prime_thirteen_powers import CENTER, STEP, LINE, INDICES, lifts, patterns, prime, sums

HALF = STEP//2
ORIGINAL = set(LINE)


def pairs(p, unit, limit):
    pivot = CENTER+p*HALF
    return [i for i in range(1, limit+1) if (pivot+i*unit) % 2
            and pivot-i*unit not in ORIGINAL and pivot+i*unit not in ORIGINAL
            and prime(pivot-i*unit) and prime(pivot+i*unit)]


def symmetric(count):
    """Exchange count opposite pairs about each possible common midpoint."""
    unit = {2: 1155, 3: 105, 4: 15}[count]
    scale = HALF//unit
    results = {}
    totals = Counter()
    for p in range(-11, 12):
        pivot = CENTER+p*HALF
        old = [i for i in range(1, 13) if (p+i)%2 == 0 and abs(p)+i <= 12]
        if len(old) < count:
            continue
        limit = isqrt(sum((i*scale)**2 for i in old[-count:]))
        choices = pairs(p, unit, limit)
        # For exchange of four pairs, match sums of two squares.
        table = defaultdict(list)
        if count == 4:
            for v, w in combinations(choices, 2):
                table[v*v+w*w].append((v,w))
        else:
            for v in choices:
                table[v*v].append((v,))
        for dist in combinations(old, count):
            removed = tuple(sorted((p+sign*i)//2 for i in dist for sign in (-1,1)))
            target = sum((i*scale)**2 for i in dist)
            best = None
            for left in combinations(choices, min(count-1, 2)):
                need = target-sum(i*i for i in left)
                if need <= left[-1]**2:
                    continue
                for right in table.get(need, ()):
                    if left[-1] >= right[0]:
                        continue
                    totals[removed] += 1
                    distances = tuple(i*unit for i in left+right)
                    key = (max(abs(j*HALF-d) for j,d in zip(dist, distances, strict=True)), distances)
                    if best is None or key < best:
                        best = key
            if best:
                extra = tuple(sorted(pivot+sign*i for i in best[1] for sign in (-1,1)))
                results[removed] = extra
    print("Pairs, removed groups, exchanges", count, len(results), sum(totals.values()))
    return results


def validate(exchanges):
    for removed, inserted in exchanges.items():
        retained = ORIGINAL-{CENTER+i*STEP for i in removed}
        assert not set(inserted) & ORIGINAL and all(map(prime, inserted))
        changed = retained | set(inserted)
        assert len(changed) == 13
        assert sums(changed, 3) == sums(LINE, 3) and sums(changed, 4) != sums(LINE, 4)


def uncovered(exchanges, k):
    return [t for t in combinations(INDICES, k)
            if all(set(t).intersection(key) for key in exchanges)]


def construct(binary, unit=390):
    """Keep exactly three originals on one of the three prime grids."""
    factors = {390: (7, 11), 330: (7, 13), 210: (11, 13)}
    period = STEP//unit
    p, q = factors[unit]
    assert p*q == period
    limit = (7 if unit == 390 else 6)*period
    allowed = [i for i in range(-limit, limit+1) if prime(CENTER+unit*i)]
    if unit == 390:
        assert len(allowed) == 278 and period == 77
    assert tuple(i for i in allowed if i % period == 0) == tuple(i*period for i in INDICES)

    def marginals(p):
        # The single-class lift uses only the cubic. The two-class lift
        # from the fourth-power search would not be valid for this search.
        multiplier = CENTER*pow(unit, -1, p)
        return sorted(tuple(sorted(z*multiplier % p for z in row))
                      for row in patterns(p, 3) if row.count(0) >= 3
                      and (len(set(row)-{0}) != 1 or lifts(row, p)))

    rows, columns = marginals(p), marginals(q)
    header = [3, len(allowed), len(rows), len(columns)]
    data = " ".join(map(str, chain(header, allowed, *rows, *columns)))
    mode = "--three" if unit == 390 else f"--three-{unit}"
    output = run([binary, mode], input=data, text=True, stdout=PIPE, check=True)
    results = sorted(tuple(map(int, line.split())) for line in output.stdout.splitlines())
    assert len(results) == len(set(results))
    all_triples = set(combinations(INDICES, 3))
    within = Counter()
    target = sums(LINE, 4)
    for row in results:
        assert len(row) == len(set(row)) == 13 and tuple(sorted(row)) == row
        assert set(row).issubset(allowed)
        pins = tuple(y//period for y in row if y % period == 0)
        assert pins in all_triples
        actual = sums(tuple(CENTER+unit*y for y in row), 4)
        assert actual[:3] == target[:3] and actual[3] != target[3]
        if max(map(abs, row)) <= 6*period:
            within[pins] += 1
    if unit == 390:
        assert len(results) == 10_638 and set(within) == all_triples and sum(within.values()) == 4267
    print("Triples and alternatives inside the endpoints", len(within), sum(within.values()))
    return results


def main():
    swaps = {}
    for m in (2,3,4):
        swaps.update(symmetric(m))
    validate(swaps)
    print("Uncovered", uncovered(swaps, 3))
    print("Uncovered counts", [len(uncovered(swaps, k)) for k in range(1,8)])
    if len(argv) != 3:
        raise SystemExit("Usage: python prime_thirteen_triples.py BINARY OUTPUT.txt")
    results = construct(Path(argv[1]).resolve())
    text = "".join(" ".join(map(str, row))+"\n" for row in results)
    Path(argv[2]).write_text(text, encoding="ascii")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    main()
