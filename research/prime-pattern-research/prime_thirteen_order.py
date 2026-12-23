"""Reassemble the original 13 rows from overlaps and check the alternatives."""
from collections import Counter
from functools import cache
from itertools import combinations
from math import isqrt
from pathlib import Path
from subprocess import check_output
import sys

from prime_thirteen_directions import FIRST, STEP
from prime_thirteen_holdout_check import prime
from prime_thirteen_order_check import original_rows, spectrum, restore, adjacent_distribution
from structure import primes_through


def number(r, col):
    return FIRST+r*STEP+col-6


def sites(order):
    return {(r, j) for r, bits in enumerate(order) for j in range(13) if bits >> j & 1}


def column_counts(order):
    return tuple(tuple(sum((a & b) >> j & 1 for a, b in zip(order, order[k:]))
                       for k in range(1, 13)) for j in range(13))


def gaps(order):
    values = sorted(number(*pos) for pos in sites(order))
    return Counter(b-a for a, b in combinations(values, 2))


def identify(original, others):
    target = gaps(original)
    differences = [gaps(other) for other in others]
    clues = {}
    for k in range(1, 13):
        for x in range(-12, 13):
            gap = k*STEP+x
            if not x or not target[gap]:
                continue
            # Direct integer differences agree with row-mask translations.
            pairs = sum(((a << x if x > 0 else a >> -x) & b).bit_count()
                        for a, b in zip(original, original[k:]))
            assert pairs == target[gap]
            survivors = sum(1 << i for i, other in enumerate(differences)
                            if other[gap] == pairs)
            clues[k, x, pairs] = survivors
    print("Positive diagonals", len(clues))
    diagonal = clues[4,-4,8]
    print("At four down, four left, alone and with either clue",
          1+diagonal.bit_count(), 1+(diagonal & clues[2,-6,8]).bit_count(),
          1+(diagonal & clues[3,-4,8]).bit_count())
    for size in range(1, 5):
        winners = []
        for subset in combinations(clues, size):
            remain = (1 << len(others))-1
            for clue in subset:
                remain &= clues[clue]
            if not remain:
                winners.append(subset)
        if winners:
            bound = min(s[-1][0] for s in winners)
            shortest = [s for s in winners if s[-1][0] == bound]
            print("Minimum clues, sets, height bound, shortest", size, len(winners), bound,
                  len(shortest), shortest[:10])
            assert (size, len(winners), bound) == (2, 34, 3)
            assert shortest[0] == ((2, -6, 8), (3, -4, 8))
            for k, x, count in shortest[0]:
                print("Clue", k, x, count, "other matches", clues[k,x,count].bit_count())
            return shortest[0]
    raise ValueError("Need more than four clues")


def sieve(rows):
    columns = [j for j in range(13) if any(mask >> j & 1 for mask in rows)]
    trial = primes_through(isqrt(number(12,12)))
    factors = {(r,j): next((p for p in trial if number(r,j) % p == 0), None)
               for r in range(13) for j in columns}
    for pos, p in factors.items():
        assert (p is None) == prime(number(*pos)) == (pos in sites(rows))
    allowed = {}
    for cut in sorted({13} | {p for p in factors.values() if p}):
        allowed[cut] = tuple(sum(1 << j for j in columns
                                 if not factors[r,j] or factors[r,j] > cut)
                             for r in range(13))
    assert list(allowed.values())[-1] == rows
    return factors, allowed


def last_rivals(rows, allowed, need):
    # Independent direct search through available row types, pruning on
    # exhausted capacities. A matching with 35 marks and no false mark
    # must have all the original marks.
    masks = tuple(dict.fromkeys(rows))
    options = [[i for i, m in enumerate(masks) if not m & ~bits] for bits in allowed]

    @cache
    def place(remaining, last, matches):
        r = 13-sum(remaining)
        if r == 13:
            return int(matches == need), ()
        count = 0
        rival = ()
        for i in options[r]:
            if remaining[i] == 0:
                continue
            left = list(remaining)
            left[i] -= 1
            more = 0 if need is None else matches+(last & masks[i]).bit_count()
            if need is not None and more+12-r > need:
                continue
            n, tail = place(tuple(left), masks[i], None if need is None else more)
            if n and (not rival or rival == rows[r:]):
                rival = (masks[i],)+tail
            count += n
        return count, rival

    count, witness = place(tuple(rows.count(m) for m in masks), 0, 0 if need else None)
    place.cache_clear()
    return count, witness


def changes(rows, order, factors):
    original, altered = sites(rows), sites(order)
    missing = sorted(number(*pos) for pos in original-altered)
    added = sorted((number(*pos), factors[pos]) for pos in altered-original)
    assert all(p and v % p == 0 for v,p in added)
    return missing, added


def main(binary):
    original = tuple(sum(1 << j for j in range(13) if prime(number(i,j))) for i in range(13))
    assert original == original_rows()
    target = spectrum(original)
    assert target[1] == 19
    factors, allowed = sieve(original)
    data = [" ".join(map(str, original))]
    data.extend(" ".join(map(str, (cut, *masks))) for cut, masks in allowed.items())
    log = check_output([Path(binary).resolve()], input="\n".join(data)+"\n", text=True)
    full = []
    counts = {}
    for line in log.splitlines():
        tag, *records = line.split()
        numbers = tuple(map(int, records))
        if tag == "Order":
            assert Counter(numbers) == Counter(original) and spectrum(numbers) == target
            full.append(numbers)
        else:
            assert tag == "Counts"
            counts[numbers[0]] = numbers[1:]
    assert counts.keys() == allowed.keys()
    assert adjacent_distribution(original) == {v: n for v,n in enumerate(counts[13]) if n}
    matches, same = restore(original, target)
    assert sorted(full) == sorted(same)
    assert len(full) == 252 and sum(counts[13]) == 389_188_800
    assert counts[13][19] == 80_230_968
    print("Original masks", *original)
    print("Descending lag counts", matches[:0:-1])
    others = sorted(set(full)-{original})
    strict = [row for row in full if column_counts(row) == column_counts(original)]
    print("Full solutions, per-column", len(full), len(strict))
    print("Prime relocations", sorted(Counter(len(sites(original)-sites(row)) for row in full).items()))
    for other in others:
        removed, added = changes(original,other,factors)
        if len(removed) == 1:
            print("One relocation", removed, added, "per-column", other in strict)
    print("Strict orders", [tuple(original.index(m)+1 for m in row) for row in strict[:10]])
    clues = identify(original, others)
    cutoffs = {}
    exact = {}
    print("Cutoff, all, 19 adjacent, every lag")
    for cut, available in allowed.items():
        good = [row for row in full if all(not a & ~b for a,b in zip(row,available,strict=True))]
        exact[cut] = good
        result = sum(counts[cut]), counts[cut][19], len(good)
        assert result[0] >= result[1] >= result[2] >= 1
        print(cut, *result)
        for kind, n in enumerate(result):
            if n == 1 and kind not in cutoffs:
                cutoffs[kind] = cut
    for kind, cut in sorted(cutoffs.items()):
        prev = max(p for p in counts if p < cut)
        if kind < 2:
            need = 19 if kind else None
            n, witness = last_rivals(original, allowed[prev], need)
            assert n == (counts[prev][19] if need else sum(counts[prev])) > 1
            assert last_rivals(original, allowed[cut], need) == (1, original)
        else:
            witness = next(row for row in exact[prev] if row != original)
        removed, added = changes(original,witness,factors)
        assert min(p for v,p in added) == cut
        print("Last rival", kind, "cut", cut, "missing", removed, "added", added,
              "masks", *witness)
    assert cutoffs == {0: 2971, 1: 2971, 2: 43}
    for k, x, value in clues:
        print("Clue pairs", k, x, value, sorted((r+1,j-6) for r,j in sites(original)
                                                if (r+k,j+x) in sites(original)))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertion checks")
    main(sys.argv[1])
