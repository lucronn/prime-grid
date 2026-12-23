"""Check each reported cell and serialize the four heptagon catalogs for offline use."""
import argparse
from collections import defaultdict
import json
from math import isqrt
from pathlib import Path
import sys


OUT = Path(__file__).resolve().parents[1] / "milestones" / "heptagons"
WIDTH = 32767
MID = WIDTH // 2
LAST = (WIDTH**2 + 1) // 2
SMALL = []
for candidate in range(2, isqrt(LAST) + 1):
    if all(candidate % p for p in SMALL if p * p <= candidate):
        SMALL.append(candidate)


def is_prime(n):
    for p in SMALL:
        if p * p > n:
            break
        if n % p == 0:
            return False
    return n > 1


def patch(half, n, radius):
    """Walk by adjacency, independently of the C++ vertical bit masks."""
    sign = 1 if half == "upper" else -1
    row, col = divmod(MID * WIDTH + MID - sign * (n - 1), WIDTH)
    seen = frontier = {(col, row)}
    for _ in range(radius):
        adjacent = set()
        for x, y in frontier:
            shift = 1 if x % 2 else -1
            adjacent.update([(x, y - 1), (x, y + 1)])
            for other in (x - 1, x + 1):
                adjacent.update([(other, y), (other, y + shift)])
        frontier = adjacent - seen
        seen = seen | frontier
    assert len(seen) == 1 + 3 * radius * (radius + 1)
    primes = []
    for x, y in seen:
        assert 0 <= x < WIDTH and 0 <= y < WIDTH
        value = 1 + sign * ((MID - y) * WIDTH + MID - x)
        assert 2 <= value <= LAST
        if is_prime(value):
            primes.append(value)
    return sorted(primes)


def residues(offsets):
    return [r for r in range(210) if all((r + d) % p for p in (2, 3, 5, 7) for d in offsets)]


def catalogs(lines):
    groups = defaultdict(list)
    tails = defaultdict(list)
    histograms = defaultdict(dict)
    for line in lines:
        side, kind, *fields = line.split()
        half = {"U": "upper", "L": "lower"}[side]
        values = list(map(int, fields))
        if kind == "patch":
            count, mask, n = values
            groups[count, half, mask].append(n)
        elif kind in ("empty", "isolated"):
            radius, *centers = values
            for n in centers:
                assert patch(half, n, radius) == ([] if kind == "empty" else [n])
                assert len(patch(half, n, radius + 1)) > (kind == "isolated")
                tails[kind].append({"half": half, "centers": [n]})
        else:
            while values[-1] == 0:
                values.pop()
            histograms[kind][half] = values

    assert set(histograms["density"]) == {"upper", "lower"}
    assert all(len(counts) == 11 for counts in histograms["density"].values())
    for count, key in [(10, "ten"), (9, "nine")]:
        entries = []
        for (size, half, mask), centers in groups.items():
            if size != count:
                continue
            centers.sort()
            copies = [patch(half, n, 3) for n in centers]
            offsets = [p - centers[0] for p in copies[0]]
            assert len(offsets) == count and mask.bit_count() == count
            assert len({p for copy in copies for p in copy}) == len(copies) * count
            for n, copy in zip(centers, copies):
                assert [p - n for p in copy] == offsets
            entries.append({"half": half, "centers": centers, "offsets": offsets})
        entries.sort(key=lambda g: (-len(g["centers"]), g["centers"][0], g["half"]))
        for half, totals in histograms["density"].items():
            assert len({n for g in entries if g["half"] == half for n in g["centers"]}) == totals[count]
        yield key, 3, count, histograms["density"], entries
        if key == "ten":
            exceptions = [g for g in entries if len(residues(g["offsets"])) > 1]
            assert len(exceptions) == 2
            yield "exceptions", 3, count, histograms["density"], exceptions
    for key in ("empty", "isolated"):
        totals = histograms[key + "-counts"]
        radius = len(totals["upper"]) + 2
        for half, counts in totals.items():
            assert len(counts) + 2 == radius
            assert counts[-1] == sum(g["half"] == half for g in tails[key])
        tails[key].sort(key=lambda g: (g["centers"][0], g["half"]))
        yield key, radius, int(key == "isolated"), totals, tails[key]


def archive(key, radius, count, histograms, groups):
    # Each file is data in a classic script so the tracker also opens via file://.
    histogram_key = "primeCountsFromZero" if radius == 3 else "maxRadiusFromThree"
    records = ",\n".join("    " + json.dumps(g, separators=(",", ":")) for g in groups)
    return (f'const heptagon{key.title()} = {{\n'
            f'  "width": {WIDTH}, "radius": {radius}, "primes": {count},\n'
            f'  "{histogram_key}": {json.dumps(histograms)},\n'
            f'  "groups": [\n{records}\n  ]\n}};\n')


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="replace catalogs after checking the scan")
    args = parser.parse_args()
    for dataset in list(catalogs(sys.stdin)):
        key, _, _, _, groups = dataset
        payload = archive(*dataset)
        path = OUT / (key + ".js")
        if args.write:
            OUT.mkdir(exist_ok=True)
            path.write_text(payload)
        else:
            assert payload == path.read_text(), f"{key} differs from the saved catalog"
        print(key, len(groups), "groups,", sum(len(g["centers"]) for g in groups), "placements")
