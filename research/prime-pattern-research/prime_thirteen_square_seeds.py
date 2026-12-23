"""Exact two-pair reconstruction and checkable midpoint trees for the whole square."""

from collections import Counter
from hashlib import sha256
from itertools import combinations
import json
from math import gcd
from pathlib import Path
from random import Random
from sys import argv

from gmpy2 import is_prime, mpz
import numpy as np

from prime_thirteen_closure import interval_primes
from prime_thirteen_directions import FIRST, STEP
from prime_thirteen_square_inside import integer_check

LOW = FIRST - 6
HIGH = FIRST + 12*STEP + 6
CELLS = tuple(c+offset for c in range(FIRST, HIGH, STEP)
              for offset in range(-6, 7) if is_prime(c+offset))
assert len(CELLS) == 35


def partition():
    groups = {}
    for r in (1, 2):
        values = [p for p in CELLS if p % 3 == r]
        assert gcd(*(p-values[0] for p in values)) == 6
        groups[r] = values
    return groups


def waves(x, y, targets, prime, levels=None):
    """Use a sparse pair queue first, then square a polynomial of indicators."""
    known = [x, y]
    if levels is not None:
        levels.append(known.copy())
    seen = set(known)
    depths = {}
    start = 0
    depth = 0
    while start < len(known) < 160:
        stop = len(known)
        depth += 1
        for i in range(start, stop):
            a = known[i]
            for b in known[:i]:
                if (a+b) % 4 != 2:
                    continue
                m = (a+b)//2
                if m not in seen:
                    seen.add(m)
                    if prime(m):
                        known.append(m)
                        if m in targets:
                            depths[m] = depth
        if levels is not None:
            levels.append(known[stop:])
        start = stop
    if start == len(known):
        return len(known), depths

    # Index j denotes x + 6j. A coefficient at 2j counts ordered
    # pairs with that midpoint, including the unchanged diagonal.
    length = (y-x)//6 + 1
    assert length < 1 << 24
    valid = np.fromiter((prime(x+6*j) for j in range(length)), dtype=np.uint8)
    indicator = np.zeros((length, 3), dtype=np.uint8)
    indicator[[(p-x)//6 for p in known], 0] = 1
    while len(depths) < len(targets):
        depth += 1
        z = mpz.from_bytes(indicator.tobytes(), 'little')
        squared = (z*z).to_bytes(6*length, 'little')
        coeffs = np.frombuffer(squared, dtype=np.uint8).reshape(length, 6)
        active = valid & coeffs[:, :3].any(axis=1)
        if np.array_equal(active, indicator[:, 0]):
            break
        if levels is not None:
            added = np.flatnonzero(active != indicator[:, 0])
            levels.append((x+6*added).tolist())
        indicator[:, 0] = active
        for p in targets:
            if active[(p-x)//6]:
                depths.setdefault(p, depth)
    return int(indicator[:, 0].sum()), depths


def two_pairs():
    groups = partition()
    best = {}
    ties = Counter()
    winners = []
    for gap in (393216, 786432):
        prime = interval_primes(HIGH-gap, LOW+gap)
        pairs = [(max(LOW-x, x+gap-HIGH), x)
                 for x in range(HIGH-gap+2, LOW, 2)
                 if prime(x) and prime(x+gap)]
        counts = Counter()
        largest = Counter()
        for radius, x in sorted(pairs):
            if len(best) == 2 and radius > max(best.values()):
                break
            r = x % 3
            y = x+gap
            counts[r, "pairs"] += 1
            if not prime(x+gap//2):
                continue
            counts[r, "midpoints"] += 1
            size, depth = waves(x, y, groups[r], prime)
            if len(depth) != len(groups[r]):
                largest[r] = max(largest[r], size)
                continue
            best.setdefault(r, radius)
            ties[r] += 1
            winners.append((x, y))
            print("Residue, radius, pair, active through last arrival", r, radius, x, y, size)
            print("Arrivals", sorted(depth.items()))
        print("Gap, counts, largest failed sets", gap, dict(counts), dict(largest))
    assert len(best) == 2 and max(best.values()) < (2*gap-HIGH+LOW)//2
    assert ties[1]*ties[2] == 1
    print("Individual radii, joint radius, ties", best, max(best.values()), ties[1]*ties[2])
    return winners


def proof(parents):
    """Keep just the ancestry of the 35 cells, in topological order."""
    needed = set(CELLS)
    for m in reversed(parents):
        if m in needed:
            needed.update(parents[m])
    rows = []
    for m, pair in parents.items():
        if m in needed:
            rows.append([m, *sorted(pair)])
    assert needed == {row[0] for row in rows}
    return rows


def three():
    """Sample the large frontiers. Every saved value has an explicit proof."""
    x, y = 18_485_251, 28_540_931
    prime = interval_primes(6001, y)
    parents = {3: (), x: (), y: ()}
    rng = Random(13)
    for depth in range(1, 16):
        fresh = {}
        for r in (1, 2):
            pool = [p for p in parents if p % 3 == r]
            if len(pool) > 1000:
                upper = sorted(pool, reverse=True)[:500]
                middle = sorted(pool, key=lambda p: abs(p-FIRST-6*STEP))[:500]
                pool = list(dict.fromkeys(upper+middle+rng.sample(pool, 1000)))
            pool.append(3)
            for a, b in combinations(pool, 2):
                m = (a+b)//2
                if m > 6001 and prime(m) and m not in parents:
                    fresh.setdefault(m, (a, b))
        for m in CELLS:
            if m in parents or m in fresh:
                continue
            for a in parents:
                if 2*m-a in parents:
                    fresh[m] = (a, 2*m-a)
                    break
        parents.update(fresh)
        if depth >= 12:
            print("Proof search round, seen, covered", depth, len(parents),
                  sum(m in parents for m in CELLS))
    assert all(m in parents for m in CELLS)
    return proof(parents)


def connect(levels, targets):
    """Maintain first arrival times while following exact parents backwards."""
    needed = set(targets)
    links = {}
    earlier = {p for row in levels for p in row}
    for index in range(len(levels)-1, 0, -1):
        row = levels[index]
        earlier.difference_update(row)
        for m in needed.intersection(row):
            a = next(p for group in levels[:index] for p in group if 2*m-p in earlier)
            links[m] = (a, 2*m-a)
            needed.update(links[m])
    return {p: links.get(p, ()) for row in levels for p in row if p in needed}


def nearby(pairs):
    links = {}
    for x, y in pairs:
        members = partition()[x % 3]
        levels = []
        _, depths = waves(x, y, members, interval_primes(x, y), levels)
        assert len(depths) == len(members)
        lags = Counter()
        for p, depth in depths.items():
            denominator = (y-x)//gcd(p-x, y-x)
            assert denominator & (denominator-1) == 0
            lags[depth-(denominator.bit_length()-1)] += 1
        print("Residue, extra rounds beyond denominator", x % 3, sorted(lags.items()))
        links.update(connect(levels, members))
    return proof(links)


def inside():
    forced, alternatives = integer_check(set(CELLS))
    (inputs, levels), = alternatives.items()
    assert set(inputs) == forced
    return proof(connect([list(inputs), *levels], CELLS))


def viewer(pairs, write):
    path = Path(__file__).with_suffix(".html")
    data = {"three": three(), "four": nearby(pairs), "inside": inside()}
    payload = json.dumps(data, separators=(",", ":"))
    start = '<script type="application/json" id="proofs">\n'
    before, rest = path.read_text().split(start)
    saved, after = rest.split("\n</script>", 1)
    if write:
        path.write_text(before+start+payload+"\n</script>"+after)
    else:
        assert saved == payload
    print("Proof rows", {k: len(rows) for k, rows in data.items()})
    print("Proof digest", sha256(payload.encode()).hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    viewer(two_pairs(), "--write" in argv)
