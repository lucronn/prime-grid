"""Maximize the first rival among all 18 positive clues at fixed step 30,030."""
import argparse
from collections import Counter
from functools import reduce
from hashlib import sha256
from itertools import combinations, product
from math import isqrt, prod
from pathlib import Path
from subprocess import PIPE, run
from tempfile import TemporaryDirectory

from flint import ctx, fmpz
import numpy as np

import prime_thirteen_clues_check as replay
import prime_thirteen_clues_gfn as fermat
from prime_thirteen_clues import (
    CELLS, GRID, HERE, PERIOD, SHORTEST, SPAN, STEP, YES,
    cell, check_domain, members, minimum_sets, pattern_classes, project, rivals,
)

FIRST = 670_239_727
BEST = 935_483_407
DISPLAYED = ((12,), (9,), (1, 10), (1, 5), (10,), (13,), (2, 4), (9,), (12,),
             (3, 4), (12,), (13,), (5, 6))
GROUPS = replay.groups(YES)
BASE = sum(1 << cell(i, j-1) for i, row in enumerate(SHORTEST) for j in row)
OPTIMUM = sum(1 << cell(i, j-1) for i, row in enumerate(DISPLAYED) for j in row)
LOW = (1 << 63) - 1
CERTIFICATE = HERE / "prime_thirteen_reach.csv"


def records(data):
    return np.column_stack(tuple(v.astype(np.uint64) for v in data))


def arithmetic(last_start):
    """Certify every failure mask twice before branching."""
    classes = pattern_classes()
    result = records(rivals(classes[0], 0, last_start + SPAN))
    table = np.zeros(PERIOD, dtype=np.uint32)
    for a in np.flatnonzero(np.gcd(np.arange(PERIOD), STEP) == 1):
        table[a] = replay.positive_mask(int(a))
    residues = replay.units(table, replay.YES)
    assert residues.tolist() == classes[0] and YES == replay.YES
    assert all(cell(*pair) == k for k, group in enumerate(GROUPS) for pair in group)
    bound = isqrt(last_start + SPAN + PERIOD)
    verified = replay.census(residues, table, replay.divisors(bound),
                             (GROUPS[:63], GROUPS[63:]), last_start)
    assert np.array_equal(records((verified[0], *verified[-2:])), result)
    print("Verified masks", len(result), sha256(result).hexdigest())
    return classes, result, table


def lists(output):
    result = set()
    for line in output.splitlines():
        if not line.startswith("List "):
            print(line)
            continue
        _, low, high = line.split()
        mask = int(low) | (int(high) << 63)
        assert mask.bit_count() == 18 and mask not in result
        result.add(mask)
    assert BASE in result
    return result


def solve(prefix, independent):
    assert len(prefix) == 1_004_355
    assert sha256(prefix).hexdigest() == "427af0751093cbf056110fc241f9bf1a6e75bfc1c49d1f34de4c76175d806f57"
    with TemporaryDirectory() as directory:
        binary = Path(directory) / "solver"
        data = Path(directory) / "rivals"
        prefix.tofile(data)
        name = "prime_thirteen_clues_verify.cpp" if independent else "prime_thirteen_clues.cpp"
        run(["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
             HERE / name, "-o", binary], check=True)
        output = run([binary, data, "--reach"], stdout=PIPE, text=True, check=True)
        return lists(output.stdout)


def representations(mask):
    return product(*(GROUPS[k] for k in members(mask)))


def first_rival(data, mask):
    starts, low, high = data.T
    lost = (low & (mask & LOW)) | (high & (mask >> 63))
    matches = np.flatnonzero(lost == 0)
    assert len(matches), "Extend the checked range"
    return int(starts[matches[0]])


def factor_checks():
    for a, total, misses in ((FIRST, 31, {(3, 1), (4, 1)}), (BEST, 12, set())):
        terms = [a+i*STEP for i in range(13)]
        divisors = [[int(p) for p, _ in fmpz(n).factor()] for n in terms]
        lost = {(i+1, j+1) for i, j in YES
                if any(pow(terms[j], p//2, p) != 1 for p in divisors[i])}
        assert len(lost) == total
        assert {(r, c) for r, c in lost if c in DISPLAYED[r-1]} == misses
        assert all(c not in SHORTEST[r-1] for r, c in lost)
        if a == BEST:
            assert {i+1: factors for i, factors in enumerate(divisors) if factors != [terms[i]]} == {
                8: [17, 79, 696719], 9: [19, 49248613], 11: [67, 239, 58439]}


def shared_divisors(sets, table):
    """Allow every representation, including square multiples of a gap."""
    possible = set()
    for mask in sets:
        for clues in representations(mask):
            weak = [p for p in replay.SMALL if
                    len({i%p for i, j in clues if (j-i)%p}) < p]
            for size in range(1, len(weak)+1):
                possible.update(prod(primes) for primes in combinations(weak, size))
    assert possible == {5, 7, 11, 35, 77}
    # If A=g*a and D=g*h, then gcd(a,h)=1. Test the Jacobi sign modulo
    # the reduced row a+i*h wherever that row is a unit modulo g.
    for g in sorted(possible):
        h = STEP//g
        a = np.arange(1, PERIOD, 2)
        a = a[np.gcd(a, h) == 1]
        low = np.zeros_like(a, dtype=np.uint64)
        high = np.zeros_like(low)
        for i in range(13):
            reduced = (a + i*h) % PERIOD
            shared = np.gcd(reduced, g)
            signs = table[reduced]
            for k, (row, gap) in enumerate(CELLS):
                if i != row:
                    continue
                lost = np.where(shared == 1, (signs & (1 << (12+gap))) == 0,
                                gap % shared != 0)
                if k < 63:
                    low[lost] |= 1 << k
                else:
                    high[lost] |= 1 << (k-63)
        assert all(((low & (m & LOW)) | (high & (m >> 63))).all() for m in sets)
    print("Excluded possible common divisors", sorted(possible))


def full_domain(sets, classes, table):
    shared_divisors(sets, table)
    # For each additional possible Jacobi class, a single explicit rival
    # per list suffices. Check it again by factoring all thirteen terms.
    rejected = {}
    extra = [b for b in classes if b and any(not b & m for m in sets)]
    assert sorted(b.bit_count() for b in extra) == [2, 10, 12]
    for bits in extra:
        domain = records(rivals(classes[bits], bits, FIRST-1+SPAN))
        for m in sets:
            if bits & m:
                continue
            a = first_rival(domain, m)
            factors = [[int(p) for p, _ in fmpz(a+i*STEP).factor()] for i in range(13)]
            assert all(pow(a+j*STEP, p//2, p) == 1 for k in members(m)
                       for i, j in GROUPS[k] for p in factors[i])
            rejected[m] = min(a, rejected.get(m, FIRST))
    kept = sets - rejected.keys()
    assert len(kept) == 86
    counts = {m: prod(len(GROUPS[k]) for k in members(m)) for m in sets}
    assert sum(counts.values()) == 2297
    total = sum(counts[m] for m in kept)
    assert total == 1723
    print("Full-domain lists", len(kept), total)
    return rejected


def transfer(sets):
    """Test every surviving list against both orientations of the base lines."""
    clues = [(i+1, j+1) for ((i, j), *_) in GROUPS]
    patterns = fermat.direct(clues)
    assert len(patterns) == 1618
    least = {m: min((m & p).bit_count() for p in patterns) for m in sets}
    assert Counter(least.values()) == {1: 6, 2: 27, 3: 56, 4: 28, 5: 2}
    assert least[OPTIMUM] == 3
    pairs = {(1 << i) | (1 << j) for m in sets for i, j in combinations(members(m), 2)}
    impossible = [pair for pair in pairs if all(pair & p for p in patterns)]
    assert all(any(not p & (1 << k) for p in patterns) for k in range(len(clues)))
    assert sum(any(m & pair == pair for pair in impossible) for m in sets) == 106
    assert [p for p in impossible if OPTIMUM & p == p] == [
        (1 << cell(3, 0)) | (1 << cell(3, 4))]
    print("Minimum failed signs across both directions", sorted(Counter(least.values()).items()))
    return least, patterns


def compatible_example(patterns, classes, data):
    """A second question fixes one input on the relaxed grid and varies the clues."""
    grid = data[:np.searchsorted(data[:, 0], GRID-SPAN, side="right")]
    low, high = (np.ascontiguousarray(column) for column in grid.T[1:])
    surviving = 0
    certified = 0
    for blocked in patterns:
        allowed = ((1 << 66)-1) ^ blocked
        # The three rivals failing one or two tests already force these choices.
        if not allowed & (1 << 8) or allowed >> 63 in (0, 1, 2):
            continue
        if not ((low & (allowed & LOW)) | (high & (allowed >> 63))).all():
            continue
        surviving += 1
        positions = [pair for k in members(allowed) for pair in GROUPS[k]]
        covered = all(len({i%p for i, j in positions if (j-i)%p}) == p for p in replay.SMALL)
        if covered and all(bits & allowed for bits in classes if bits):
            certified += 1
    assert (surviving, certified) == (360, 256)
    print("Compatible sign patterns passing the first and sufficient checks", surviving, certified)

    # Reverse orientation, d=488, S congruent to 1 mod 30,030.
    mask = 0
    for k, (i, gap) in enumerate(CELLS):
        base = 560 - 6*i
        if fermat.jacobi(gap*STEP, 1+pow(base, fermat.N, PERIOD)) == 1:
            mask |= 1 << k
    assert (mask ^ ((1 << 66)-1)) in patterns
    keys = list(members(mask))
    assert len(keys) == 35
    flips = (1 << cell(0, 11)) | (1 << cell(11, 0))
    losses = np.concatenate([project(grid.T, keys),
                             project(rivals(classes[flips], flips), keys)])
    best = minimum_sets(losses, len(keys))
    optional, deletions, _ = replay.maximum_deletions(len(keys), losses)
    full = (1 << len(keys)) - 1
    rebuilt = sorted(full ^ sum(1 << optional[k] for k in members(int(deleted)))
                     for deleted in deletions)
    assert rebuilt == best and len(best) == 254 and all(m.bit_count() == 23 for m in best)
    example = 32313477620851446037
    assert example & mask == example
    assert sum(1 << keys.index(k) for k in members(example)) in best
    clues = [GROUPS[k][0] for k in members(example)]
    check_domain(clues, classes)
    print("Example for d=488, descending", [(i+1, j+1) for i, j in clues])


def describe(sets, data, classes, table):
    encoded = ''.join(f'{m&LOW} {m>>63}\n' for m in sorted(sets)).encode()
    assert len(sets) == 119
    assert sha256(encoded).hexdigest() == "05c7d6cd738ec4b67c7276152799b6b47f0e80d998858cc8719cc592753c693e"
    thresholds = {mask: first_rival(data, mask) for mask in sorted(sets)}
    assert min(thresholds.values()) == thresholds[BASE] == FIRST
    assert sorted(thresholds.values())[-2:] == [881_394_583, BEST]
    assert thresholds[OPTIMUM] == BEST
    changes = {m: (BASE ^ m).bit_count()//2 for m in sets}
    assert min(changes[m] for m in sets - {BASE}) == changes[OPTIMUM] == 5
    winners = list(representations(OPTIMUM))
    factor_checks()
    assert len(winners) == 12
    for clues in winners:
        check_domain(clues, classes)
    print("First repeat", BEST, "final term", BEST + SPAN, "optimal lists", len(winners))
    print("Changes from the first list", sorted(Counter(changes.values()).items()))
    forced = (1 << cell(1, 8)) | (1 << cell(12, 5))
    assert reduce(int.__and__, sets) == forced
    assert all(len(GROUPS[k]) == 1 for k in members(forced))
    rejected = full_domain(sets, classes, table)
    kept = sets - rejected.keys()
    assert reduce(int.__and__, kept) == forced
    assert sorted(thresholds[m] for m in kept)[-2:] == [881_394_583, BEST]
    print("Common cells", [(i+1, j+1) for k in members(forced) for i, j in GROUPS[k]])
    least, patterns = transfer(sets)
    compatible_example(patterns, classes, data)
    lines = ["mask_hex,first_rival_in_180_classes,changed_tests,min_failed_prize_signs,earlier_witness"]
    lines.extend(f"{m:017x},{thresholds[m]},{changes[m]},{least[m]},{rejected.get(m, '')}"
                 for m in sorted(sets, key=lambda m: (-thresholds[m], m)))
    return "\n".join(lines) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--search", choices=("rows", "rivals"), help="repeat an exhaustive search")
    args = parser.parse_args()
    ctx.threads = 1
    classes, data, table = arithmetic(1_000_000_000)
    size = np.searchsorted(data[:, 0], FIRST)
    certificate = CERTIFICATE.read_text()
    if args.search:
        choices = solve(data[:size], args.search == "rivals")
    else:
        choices = {int(line.split(",")[0], 16) for line in certificate.splitlines()[1:]}
    assert describe(choices, data, classes, table) == certificate


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    main()
