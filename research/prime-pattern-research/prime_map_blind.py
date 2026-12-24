"""Hide central cells in the public, complete dense-patch catalog."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from functools import lru_cache
from hashlib import sha256
import json
from itertools import combinations
from math import isqrt
from pathlib import Path
import re

from flint import fmpz


WIDTH = 32_767
MID = WIDTH//2
LIMIT = (WIDTH*WIDTH+1)//2
SPLIT = 1 << 28
CENTER = 1 << 24
DIGEST = "6745296f5362db3e8aede81185491386b6ad40ee402062c5d1f0573227688ada"
SMALL = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
OFFSETS = [(x, y) for x in range(3, -4, -1) for y in range(-3, 4)]


def catalog(path):
    data = path.read_bytes()
    assert sha256(data).hexdigest() == DIGEST
    for layout, expected in (("rows", 536543274), ("spiral", 536445012)):
        part = data.decode().split("\n"+layout+": {", 1)[1]
        assert int(re.match(r"\s*complete: (\d+),", part)[1]) == expected
        dense = part.split("dense: {", 1)[1].split("\n  }", 1)[0]
        groups = re.findall(r"^    (\d+): (\[.*?^    \]),", dense, re.M | re.S)
        assert [int(k) for k, _ in groups] == list(range(10, 13 if layout == "rows" else 15))
        yield layout, [(int(k), json.loads(block)) for k, block in groups]


def patch(layout, center):
    d = center-1
    if layout == "rows":
        y = (d+MID)//WIDTH
        x = d-y*WIDTH
        values = tuple(center+a+WIDTH*b for a, b in OFFSETS)
    else:
        r = (isqrt(2*d-1)+1)//2
        s = d-2*r*(r-1)
        x, y = (r, s-r) if s <= 2*r else (3*r-s, r)

        def number(i, j):
            assert i+j > 0 or (i+j == 0 and i <= 0)
            if i >= j:
                return 2*i*i-i+j+1
            return 2*j*j+j-i+1

        values = tuple(number(x+a, y+b) for a, b in OFFSETS)
    assert max(abs(x), abs(y))+3 <= MID and values[24] == center
    assert min(values) > 1 and max(values) <= LIMIT and len(set(values)) == 49
    return values


@lru_cache(maxsize=65536)
def prime(n):
    return bool(fmpz(n).is_prime())


def factor(n):
    if n % 2 == 0:
        return 2
    return next((d for d in range(3, isqrt(n)+1, 2) if n % d == 0), n)


def reconstruct(layout, groups):
    observed = set()
    blind = defaultdict(list)
    repeats = 0
    for count, masks in groups:
        previous = 0
        for centers in masks:
            repeats += len(centers) >= 3
            for n in centers:
                assert n not in observed
                observed.add(n)
                values = patch(layout, n)
                mask = sum(1 << i for i, v in enumerate(values) if prime(v))
                assert mask.bit_count() == count
                if n == centers[0]:
                    assert mask > previous
                    previous = mask
                assert mask == previous
                visible = mask & ~CENTER
                if visible.bit_count() >= 10:
                    blind[visible].append(n)
        print(layout, "full size, groups, placements", count, len(masks), sum(map(len, masks)))
    assert repeats == (212 if layout == "rows" else 9)
    print(layout, "placements, 3+ groups, eligible, masks, singletons, repeated",
          len(observed), repeats, sum(map(len, blind.values())), len(blind),
          sum(len(ns) == 1 for ns in blind.values()), sum(len(ns) > 1 for ns in blind.values()))
    return blind


def compare(layout, blind, cutoff):
    kept = defaultdict(list)
    for mask, centers in blind.items():
        for n in centers:
            if all(p > cutoff or p == n or n % p for p in SMALL):
                kept[mask].append(n)
    conflict = 0
    disjoint = 0
    example = None
    scores = Counter()
    for mask, centers in kept.items():
        if len({prime(n) for n in centers}) == 2:
            conflict += 1
            for n in centers:
                assert prime(n) == (factor(n) == n)
            pairs = ((a, b) for a in centers if prime(a) for b in centers if not prime(b))
            for a, b in pairs:
                if set(patch(layout, a)).isdisjoint(patch(layout, b)):
                    disjoint += 1
                    example = example or (hex(mask), a, b, factor(b))
                    break
        train = {prime(n) for n in centers if max(patch(layout, n)) <= SPLIT}
        for n in centers:
            if min(patch(layout, n)) <= SPLIT:
                continue
            scores["test"] += 1
            scores["prime"] += prime(n)
            if len(train) == 1:
                answer, = train
                scores["covered"] += 1
                scores["correct"] += answer == prime(n)
                scores["control"] += not prime(n)
                scores["missed"] += prime(n) and not answer
                scores["false"] += answer and not prime(n)
    print(layout, "cut, repeated, conflicts, disjoint, example", cutoff,
          sum(len(ns) > 1 for ns in kept.values()), conflict, disjoint, example)
    print("Test, prime, covered, correct, composite control, missed prime, false prime",
          *(scores[name] for name in ("test", "prime", "covered", "correct", "control", "missed", "false")))
    if cutoff == 37 and example:
        pair_check(layout, example)


def local_maxima():
    """Two independent row-layout searches for congruence-compatible prime sets."""
    offsets = [a+WIDTH*b for a, b in OFFSETS]
    assert Counter(d % 6 for d in offsets if d) == {i: 8 for i in range(6)}
    masks = {(1 << 49)-1}
    for p in SMALL[:7]:
        choices = [sum(1 << i for i, d in enumerate(offsets) if (d+n) % p) for n in range(p)]
        masks = {mask & keep for mask in masks for keep in choices}
        print("Through, max full, max neighbors with prime center", p, max(m.bit_count() for m in masks),
              max(m.bit_count()-1 for m in masks if m & CENTER))
    # Direct mod-210 wheel. Only 11, 13, 17 could still cover every residue.
    pools = {tuple(d for d in offsets if all((n+d) % p for p in (2, 3, 5, 7)))
             for n in range(210)}
    assert max(map(len, pools)) <= 17
    for need_center in (False, True):
        best = max(m.bit_count() for m in masks if not need_center or m & CENTER)
        witness = ()
        for pool in sorted(pools):
            if need_center and 0 not in pool:
                continue
            for size in range(len(pool), max(best, len(witness))-1, -1):
                for group in combinations(pool, size):
                    if need_center and 0 not in group:
                        continue
                    if all(len({d % p for d in group}) < p for p in (11, 13, 17)):
                        assert size <= best
                        witness = group
                        break
        assert len(witness) == best
        print("Require center, total admissible count, witness", need_center, best, witness)


def row_ceiling():
    """Scan only center classes that still permit thirteen simultaneous primes."""
    offsets = tuple(a+WIDTH*b for a, b in OFFSETS)
    assert -min(offsets) == max(offsets) == 98_304
    low, high = 2-min(offsets), LIMIT-max(offsets)
    assert low == 98306 and high == 536739841
    side = WIDTH-6
    assert (side*side-1)//2-3*(side+1) == 536_543_274

    def valid(center):
        return 3 <= (center-1+MID) % WIDTH < WIDTH-3

    exceptions = [n for n in range(low, low+16) if valid(n)]
    assert all(sum(factor(n+d) == n+d for d in offsets) < 13 for n in exceptions)
    modulus = 1
    classes = {0: offsets}
    for p in SMALL[:7]:
        pending = {}
        for r, group in classes.items():
            for n in range(r, modulus*p, modulus):
                left = tuple(d for d in group if (n+d) % p)
                if len(left) >= 13:
                    assert n not in pending
                    pending[n] = left
        classes = pending
        modulus *= p
        if p >= 7:
            assert all(len(group) == 13 for group in classes.values())
        print("Modulus, 13-compatible classes, distinct sets", modulus, len(classes), len(set(classes.values())))
        if p == 7:
            print("Residues mod 210 and center included", [(r, 0 in group) for r, group in sorted(classes.items())])
        if p == 13:
            print("Eligible center classes mod 30030", *sorted(classes))
    seen = after = 0
    best = Counter()
    near = []
    # Independently construct a short prime table for a divisor-only second proof.
    primes = [p for p in range(2, isqrt(LIMIT)+1) if factor(p) == p]
    assert tuple(primes[:len(SMALL)]) == SMALL
    larger = primes[len(SMALL):]
    terminal = []
    for r, group in classes.items():
        start = low+16+(r-low-16) % modulus
        assert start % modulus == r and start+min(group) > 17
        for n in range(start, high+1, modulus):
            if not valid(n):
                continue
            seen += 1
            if any(n+d != p and (n+d) % p == 0 for p in SMALL[7:] for d in group):
                continue
            after += 1
            strike = next(p for p in larger if any(n+d > p and (n+d) % p == 0 for d in group))
            terminal.append((strike, n))
            hits = sum(prime(n+d) for d in group)
            assert hits < 13
            if hits == 12:
                missing, = [n+d for d in group if factor(n+d) != n+d]
                near.append((n, missing, factor(missing)))
            best[hits] += 1
    cutoff, witness = max(terminal)

    def open_cells(n, limit):
        return [n+d for d in offsets if all(n+d == p or (n+d) % p for p in primes if p <= limit)]

    # Restrict the table before replaying all 49 positions rather than just the 13.
    primes = [p for p in primes if p <= cutoff]
    assert len(open_cells(witness, cutoff-1)) == 13
    assert all(len(open_cells(n, cutoff)) <= 12 for _, n in terminal)
    assert all(len(open_cells(n, cutoff)) <= 12 for n in exceptions)
    print("Sufficient prime, number of primes, last centers", cutoff, len(primes),
          [n for p, n in terminal if p == cutoff])
    print("Twelve of thirteen, center, failed entry and first divisor", near)
    print("Small exceptions, admissible through 17, through 37, final histogram",
          len(exceptions), seen, after, sorted(best.items()))


def pair_check(layout, example):
    mask, a, b, divisor = example
    cases = []
    for center in (a, b):
        values = patch(layout, center)
        cases.append({OFFSETS[i] for i, n in enumerate(values) if factor(n) == n})
    assert cases[0] == cases[1] | {(0, 0)} and (0, 0) not in cases[1]
    assert int(mask, 16) == sum(1 << OFFSETS.index(point) for point in cases[1])
    factors = []
    rest = b
    while rest > 1:
        factors.append(factor(rest))
        rest //= factors[-1]
    assert factors[0] == divisor
    print(layout, "center pair, factors, common prime offsets", a, b, factors, sorted(cases[1]))


def residues(blind):
    rejected = set()
    for p in SMALL[:6]:
        total = forced = excluded = 0
        for mask, centers in blind.items():
            offsets = [a+WIDTH*b for i, (a, b) in enumerate(OFFSETS) if mask >> i & 1]
            allowed = set(range(p)) - {-d % p for d in offsets}
            for n in centers:
                if min(n, n+min(offsets)) <= p:
                    continue
                assert n % p in allowed
                total += 1
                forced += len(allowed) == 1
                if allowed == {0}:
                    assert n % p == 0 and not prime(n)
                    excluded += 1
                    rejected.add(n)
        print("Row modulus, eligible, forced residue, forced composite", p, total, forced, excluded)
    direct = {n for group in blind.values() for n in group if any(n > p and n % p == 0 for p in SMALL[:6])}
    assert rejected <= direct
    print("Distinct inferred and directly excluded row centers through 13", len(rejected), len(direct))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep catalog checks enabled")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("catalog", type=Path)
    for layout, groups in catalog(cli.parse_args().catalog):
        blind = reconstruct(layout, groups)
        for cutoff in (1, 13, 37):
            compare(layout, blind, cutoff)
        if layout == "rows":
            residues(blind)
            local_maxima()
            row_ceiling()
