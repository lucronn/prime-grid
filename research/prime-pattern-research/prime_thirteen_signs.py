"""Minimum ordinary square clues compatible with a progression of GFN row signs."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from contextlib import redirect_stdout
from hashlib import sha256
from itertools import combinations
from math import gcd, isqrt, prod
from pathlib import Path
from subprocess import PIPE, run
from tempfile import TemporaryDirectory

import numpy as np
from flint import ctx, fmpz
from gmpy2 import jacobi

import prime_thirteen_clues_gfn as fermat
import prime_thirteen_reach as reach
from prime_thirteen_clues import (CELLS, GRID, HERE, PERIOD, SMALL, SPAN, START, STEP,
                                  check_domain, members, rivals)

FULL = (1 << len(CELLS)) - 1
LOW = reach.LOW
FLIPS = (1 << reach.cell(0, 11)) | (1 << reach.cell(11, 0))
BEST = 0x29304288382030585
FIRST = 1_610_598_727
CERTIFICATE = HERE / "prime_thirteen_signs.csv"


def sign_mask(d, direction, common):
    """Bits set for positive signs, checked both on full differences and locally."""
    assert gcd(common, STEP) == 1
    bases = [(d + 36 + 6*direction*(i-6))*common for i in range(13)]
    den = [1 + pow(b, fermat.N, PERIOD) for b in bases]
    positive = 0
    for k, (i, delta) in enumerate(CELLS):
        radicand = STEP*delta
        sign = int(jacobi(radicand, den[i]))
        negative = [p for p in fermat.PRIMES if fermat.odd_valuation(radicand, p)
                    and fermat.negative(p, bases[i])]
        assert sign == (-1)**len(negative)
        if sign == 1:
            positive |= 1 << k
    return positive


def windows():
    import prime_thirteen_bases as bases
    from gfn_discovery_field_forecast import SCREEN42, advance, digest
    from gfn_discovery_field_reverse import rebuild
    import gfn_discovery_parity_grid as grid

    with redirect_stdout(None):
        columns = grid.axis()
        rows = grid.select(columns)
        masks = rebuild(columns, rows)
        masks[42], _ = advance(columns, rows, masks[41], 41)
    assert digest(masks[42]) == SCREEN42 and masks[42].sum() == 3_603_715
    lines = bases.line_cells(columns, rows)
    depth = np.zeros(len(lines), dtype=int)
    for cut, count in [(32, 3717), (40, 210), (41, 141), (42, 112)]:
        keep = masks[cut].ravel()[lines[:, 1:]].all(axis=1)
        assert keep.sum() == count
        depth[keep] = cut
    for (rank, *window), cut in zip(lines, depth, strict=True):
        for index, cell in enumerate(window):
            i, j = divmod(int(cell), grid.SIZE)
            if not index:
                d = rows[i].d
                factors = sorted(grid.VARIABLE[t] for t in rows[i].pair + columns[j][1])
                common = prod(factors)
            assert rows[i].key*columns[j][0] == (d+6*index)*common
        yield int(rank), d, common, int(cut)


def allowed(lines):
    clues = [(i+1, j+1) for ((i, j), *_) in reach.GROUPS]
    relaxed = {FULL ^ failure for failure in fermat.direct(clues)}
    assert len(relaxed) == 1618
    powers = defaultdict(list)
    for s in range(1, STEP):
        if gcd(s, STEP) == 1:
            powers[pow(s, fermat.N, STEP)].append(s)
    assert len(powers) == 45 and {len(group) for group in powers.values()} == {128}
    triples = defaultdict(list)
    for d in fermat.STARTS:
        for direction in (1, -1):
            for power, examples in powers.items():
                triples[sign_mask(d, direction, examples[0])].append((d, direction, power))
    assert set(triples) == relaxed
    assert Counter(map(len, triples.values())) == {1: 1616, 2: 2}
    # Store each test separately in its row. The even base modulo D
    # determines all odd local signs, and every denominator is 1 mod 8.
    half = STEP//2
    denominators = [1+pow(2*b, fermat.N, PERIOD) for b in range(half)]
    lookups = []
    for i in range(13):
        tests = [(1 << k, delta*STEP) for k, (r, delta) in enumerate(CELLS) if i == r]
        lookups.append([sum(bit for bit, a in tests if jacobi(a, n) == 1) for n in denominators])
    actual = defaultdict(list)
    for rank, d, common, cut in lines:
        for direction in (1, -1):
            signs = sum(table[((d+36)//2 + 3*direction*(i-6))*common % half]
                        for i, table in enumerate(lookups))
            assert (d, direction, pow(common, fermat.N, STEP)) in triples[signs]
            if cut == 42:
                assert signs == sign_mask(d, direction, common)
            actual[signs].append((rank, d, direction, common, cut))
    return triples, actual


def survivors(patterns, data):
    # These three rivals force test 8 and either the last test or both
    # other tests on row 13. Check the masks before using that shortcut.
    for start, low_bits, high_bits in [(139300327, 256, 0), (1216543, 0, 5), (23148823, 0, 6)]:
        assert tuple(data[np.searchsorted(data[:, 0], start)]) == (start, low_bits, high_bits)
    _, low, high = data.T
    low, high = map(np.ascontiguousarray, (low, high))
    possible = []
    for mask in sorted(patterns):
        if not mask & (1 << 8) or mask >> 63 in (0, 1, 2):
            continue
        if ((low & (mask & LOW)) | (high & (mask >> 63))).all():
            possible.append(mask)
    assert len(possible) == 360
    return possible


def search(work, primary, queries, alternate):
    """Do not mix the pair of searches or assume their enumeration orders agree."""
    root = Path(work)
    name = "prime_thirteen_signs_verify" if alternate else "prime_thirteen_signs"
    binary = root/name
    if not binary.exists():
        run(["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
             HERE/(name+".cpp"), "-o", binary], check=True)
    primary.tofile(root/"primary")
    (root/"queries").write_text("".join(f"{a & LOW} {a >> 63} {n}\n" for a, n in queries))
    output = run([binary, root/"primary", root/"queries"], stdout=PIPE, text=True, check=True)
    lists = set()
    calls = []
    for line in output.stdout.splitlines():
        fields = line.split()
        index = int(fields[1])
        assert index == len(calls)
        if fields[0] == "Stats":
            calls.append(int(fields[3 if alternate else 2]))
            continue
        assert fields[0] == "List"
        allowed, budget = queries[index]
        mask = int(fields[2]) | (int(fields[3]) << 63)
        assert not mask & ~allowed and mask.bit_count() <= budget
        assert (allowed, mask) not in lists
        lists.add((allowed, mask))
    assert len(calls) == len(queries)
    print(name, "queries, decisions or nodes, lists", len(calls), sum(calls), len(lists))
    return lists


def nonunit_checks(sets, table):
    """Exclude starts with gcd > 1 for every concrete column choice at once."""
    todo = defaultdict(set)
    for mask in sets:
        # A factor of 2 or 3 in a discarded square could affect divisibility.
        # Count a row class only if every choice in its group covers it.
        weak = [p for p in SMALL if
                len({CELLS[k][0] % p for k in members(mask)
                     if all((j-i) % p for i, j in reach.GROUPS[k])}) < p]
        assert all(p >= 5 for p in weak)
        for size in range(1, len(weak)+1):
            for parts in combinations(weak, size):
                todo[prod(parts)].add(mask)
    for g, group in sorted(todo.items()):
        step = STEP//g
        a = np.arange(1, PERIOD, 2)
        a = a[np.gcd(a, step) == 1]
        low = np.zeros(len(a), dtype=np.uint64)
        high = np.zeros_like(low)
        for i in range(13):
            reduced = (a+i*step) % PERIOD
            shared = np.gcd(reduced, g)
            for k, (row, gap) in enumerate(CELLS):
                if row != i:
                    continue
                bad = np.where(shared == 1, (table[reduced] & (1 << (12+gap))) == 0,
                               gap % shared != 0)
                if k < 63:
                    low[bad] |= 1 << k
                else:
                    high[bad] |= 1 << (k-63)
        open_masks = [m for m in group if not ((low & (m & LOW)) | (high & (m >> 63))).all()]
        print("Gcd, test sets, unresolved", g, len(group), len(open_masks))
        assert not open_masks, open_masks[:2]


def panel(bits, classes, table, limit, first_block=0):
    """Check each additional class with both ordinary arithmetic sieves."""
    good = classes[bits]
    assert 0 <= first_block*PERIOD <= limit and limit+SPAN+PERIOD < 1 << 32
    data = reach.records(rivals(good, bits, limit+SPAN, first_block=first_block))
    sieve = reach.replay
    groups = (reach.GROUPS[:63], reach.GROUPS[63:])
    bound = isqrt(limit+SPAN+PERIOD)
    check = sieve.census(np.array(good), table, sieve.divisors(bound), groups,
                         limit, first_block=first_block)
    assert np.array_equal(reach.records((check[0], *check[-2:])), data)
    return data


def earliest(data, mask):
    starts, low, high = data.T
    matches = np.flatnonzero(((low & (mask & LOW)) | (high & (mask >> 63))) == 0)
    if len(matches):
        return int(starts[matches[0]])
    return None


def extra_units(sets, classes, table, flips):
    excluded = {}
    for bits in classes:
        if not bits:
            continue
        possible = [mask for mask in sets if not bits & mask]
        if not possible:
            continue
        data = flips if bits == FLIPS else panel(bits, classes, table, GRID-SPAN)
        for mask in possible:
            start = earliest(data, mask)
            if start is not None:
                excluded[mask] = min(start, excluded.get(mask, GRID))
        print("Additional class, sets, excluded so far", hex(bits), len(possible), len(excluded))
    return excluded


def count_choices(mask):
    return prod(len(reach.GROUPS[k]) for k in members(mask))


def trace(matches, actual):
    """A shared window can support many lists. A shared list can fit several windows."""
    for cut, expected in [(0, (34, 564, 255, 255)), (32, (12, 332, 17, 17)),
                          (40, (347, 19989, 22, 18)), (41, (167, 6657, 14, 11)),
                          (42, (159, 6171, 12, 9))]:
        totals = Counter()
        by_pattern = defaultdict(set)
        for allowed, group in actual.items():
            for rank, d, direction, common, depth in group:
                if depth < cut:
                    continue
                totals[allowed] += 1
                by_pattern[allowed].add((rank, d, direction))
        n = min(m.bit_count() for a, m in matches if a in totals)
        found = {(a, m) for a, m in matches if a in totals and m.bit_count() == n}
        lists = {m for _, m in found}
        patterns = {a for a, m in found}
        oriented = {w for a in patterns for w in by_pattern[a]}
        row = (len(lists), sum(map(count_choices, lists)), len(oriented),
               len({(r, d) for r, d, _ in oriented}))
        assert row == expected
        print("Cut, windows, patterns, minimum, counts", cut, totals.total()//2, len(totals), n, row)


def selected(classes, table, actual, lists, flips):
    live = {a for a, group in actual.items() if any(x[-1] == 42 for x in group)}
    print("Raw by size", Counter(m.bit_count() for _, m in lists))
    print("Raw live by size", Counter(m.bit_count() for a, m in lists if a in live))
    masks = {m for _, m in lists}
    excluded = extra_units(masks, classes, table, flips)
    nonunit_checks(masks - excluded.keys(), table)
    kept = {(a, m) for a, m in lists if m not in excluded}
    print("Kept by size", Counter(m.bit_count() for _, m in kept))
    for n in sorted({m.bit_count() for a, m in kept}):
        grouped = {m for a, m in kept if m.bit_count() == n}
        print("Width, sets, concrete", n, len(grouped), sum(map(count_choices, grouped)))
    trace(kept, actual)
    return kept, excluded


def extend(sets, classes, table):
    """Every retained test set permits only the original 180 residue classes."""
    assert all(not (bits and not bits & m) for m in sets for bits in classes)
    first = {}
    block = (GRID-SPAN)//PERIOD
    while len(first) < len(sets):
        last = (block+4000)*PERIOD-1
        data = panel(0, classes, table, last, first_block=block)
        for mask in sets - first.keys():
            start = earliest(data, mask)
            if start is not None:
                assert start > GRID-SPAN
                first[mask] = start
        print("Checked through start, repeats found", last, len(first))
        block += 4000
        del data
    return first


def witness(start, mask):
    """Factor each row. All selected radicands are units, so the roots lift."""
    assert gcd(start, STEP) == 1
    terms = [start+i*STEP for i in range(13)]
    primes = [[int(p) for p, _ in fmpz(t).factor()] for t in terms]
    missing = {(i, j) for i, j in reach.YES
               if any(pow(terms[j], p//2, p) != 1 for p in primes[i])}
    assert all(not missing.intersection(reach.GROUPS[k]) for k in members(mask))
    return [i+1 for i, t in enumerate(terms) if not fmpz(t).is_prime()], len(missing)


def live_minima(work, primary, flips, classes, table, actual, possible, kept, both):
    """All sizes, both directions, for every distinct 42-bit sign pattern."""
    live = {a: [x for x in group if x[-1] == 42] for a, group in actual.items()
            if any(x[-1] == 42 for x in group)}
    initial = set(possible) & live.keys()
    assert len(live) == 194 and len(initial) == 42
    assert sum(len(live[a]) for a in initial) == 51
    assert {b for a in initial for b in classes if not b & a} == {0, FLIPS}
    eligible = {a for a in initial if earliest(flips, a) is None}
    assert len(eligible) == 36
    samples = {}
    for a, m in sorted(kept):
        if a in live:
            samples.setdefault(a, m)
    assert len(samples) == 7
    combined = np.concatenate([primary, flips])
    for n in range(21, 25):
        queries = [(a, n) for a in sorted(eligible - samples.keys())]
        found = search(work, combined, queries, True)
        assert all(m.bit_count() == n for a, m in found)
        for a, m in sorted(found):
            if a not in samples and all(b in (0, FLIPS) or b & m for b in classes):
                samples[a] = m
        assert all(a in samples for a, m in found)
    assert samples.keys() == eligible
    assert all(earliest(primary, m) is None and earliest(flips, m) is None
               for m in samples.values())
    nonunit_checks(set(samples.values()), table)
    if both:
        checks = [(a, m.bit_count()-1) for a, m in sorted(samples.items()) if m.bit_count() > 21]
        assert not search(work, combined, checks, False)

    costs = defaultdict(list)
    for a, m in samples.items():
        for rank, d, direction, common, cut in live[a]:
            costs[rank, d].append(m.bit_count())
    counts = Counter(min(sizes) for sizes in costs.values())
    assert counts == {20: 9, 21: 16, 22: 9, 23: 5, 24: 1}
    assert Counter(len(live[a]) for a in eligible) == {1: 29, 2: 5, 3: 2}
    assert sum(map(len, costs.values())) == 45
    print("Distinct windows by least number of tests", sorted(counts.items()))

    # If all common positive clues fail to distinguish two starts, any
    # subset fails as well. Include every column choice for a signed gap.
    pairs = [(a, b) for a, b in combinations(sorted(initial), 2)
             if earliest(primary, a & b) is None]
    assert len(pairs) == 1
    a, b = pairs[0]
    common = a & b
    rival = earliest(flips, common)
    assert common.bit_count() == 27 and rival == 2_860_063
    assert witness(rival, common)[0] == [1, 9]
    print("One remaining pair", hex(a), hex(b), "common cells", sum(
        len(reach.GROUPS[k]) for k in members(common)), "rival", rival)
    return samples


def identify(triples, actual, kept, first, primary):
    """Identify the two surviving products and the smallest sign-only sublist."""
    assert all(sum(len(g) for a, g in triples.items() if not m & ~a) == 1
               for b, m in kept if m.bit_count() == 19 or any(x[-1] == 42 for x in actual[b]))
    smaller = [m for a, m in kept if m.bit_count() == 19]
    live = [m for a, m in kept if m.bit_count() == 20 and any(x[-1] == 42 for x in actual[a])]
    assert max(first[m] for m in smaller) == 1_176_139_303
    assert sorted(first[m] for m in live)[-2:] == [974_190_727, FIRST]
    assert max((s & m).bit_count() for s in smaller for m in live) == 15
    last = max(first.values())
    winning = [(a, m) for a, m in kept if first[m] == last]
    assert len(winning) == 1
    target, mask = winning[0]
    assert mask == BEST and first[mask] == FIRST and count_choices(mask) == 54
    assert triples[target] == [(476, 1, 21121)]
    assert sorted(s % STEP for r, d, v, s, c in actual[target] if c == 42) == [7633, 21031]
    assert witness(FIRST, BEST) == ([3, 4, 5, 7, 9, 12, 13], 21)
    assert target & (1 << reach.cell(2, 9))
    assert (FIRST+2*STEP) % 73 == 0 and pow(FIRST+9*STEP, 36, 73) == 72
    keys = list(members(mask))
    losses = np.array([sum(1 << i for i, k in enumerate(keys) if not a & (1 << k))
                       for a in triples if a != target], dtype=np.uint64)
    shortest = reach.minimum_sets(losses, len(keys))
    optional, deleted, _ = reach.replay.maximum_deletions(len(keys), losses)
    reconstructed = sorted(((1 << len(keys))-1) ^ sum(1 << optional[i] for i in members(int(s)))
                           for s in deleted)
    assert shortest == reconstructed and len(shortest) == 130
    assert all(s.bit_count() == 8 for s in shortest)
    eight = [reach.GROUPS[keys[i]][0] for i in members(shortest[0])]
    print("Smallest subset for the sign triple", [(i+1, j+1) for i, j in eight])

    # The any-size obstruction on the screened geometry does not hold in
    # the relaxed domain. Exhibit one list fitting two different triples.
    shared = 0x22303109222829511
    check_domain([reach.GROUPS[k][0] for k in members(shared)], reach.pattern_classes())
    assert earliest(primary, shared) is None
    examples = [triple for a, group in triples.items() if not shared & ~a for triple in group]
    assert sorted(examples) == [(472, -1, 3721), (494, -1, 19111)]
    print("Relaxed example", hex(shared), examples)


def certificate(kept, first, actual, triples, samples):
    rows = ["width,allowed_hex,tests_hex,d,direction,power_mod_30030,last_cut,choices,first_rival"]
    chosen = kept | set(samples.items())
    for a, m in sorted(chosen, key=lambda t: (t[1].bit_count(), -first.get(t[1], 0), t[1])):
        assert len(triples[a]) == 1
        d, direction, power = triples[a][0]
        cut = max(w[-1] for w in actual[a])
        rows.append(f"{m.bit_count()},{a:017x},{m:017x},{d},{direction},{power},{cut},"
                    f"{count_choices(m)},{first.get(m, '')}")
    return "\n".join(rows)+"\n"


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--both", action="store_true", help="repeat the longer binary search too")
    parser.add_argument("--export", type=Path, help="write the results to a new CSV")
    args = parser.parse_args()
    ctx.threads = 1
    triples, actual = allowed(windows())
    classes, primary, table = reach.arithmetic(GRID-SPAN)
    assert all(fmpz(START+i*STEP).is_prime() for i in range(13))
    assert witness(START, FULL) == ([], 0)
    possible = survivors(triples, primary)
    queries = [(a, 20) for a in possible]
    with TemporaryDirectory() as directory:
        matches = search(directory, primary, queries, True)
        encoded = "".join(f"{a:x} {m:x}\n" for a, m in sorted(matches)).encode()
        assert sha256(encoded).hexdigest() == "c08d60ce3f2c0a4771cb2b0c3317267ba5eebabf6fedf64ec8f6b39d35b9f8e7"
        assert Counter(m.bit_count() for a, m in matches) == {19: 87, 20: 12640}
        if args.both:
            assert matches == search(directory, primary, queries, False)
        # At 19 cover the relaxed domain. At 20 we need only signs attained
        # after the 40-bit cut, which includes the two later cuts.
        after40 = {a for a, group in actual.items() if any(x[-1] >= 40 for x in group)}
        restricted = {(a, m) for a, m in matches if m.bit_count() == 19 or a in after40}
        assert len(restricted) == len({m for a, m in restricted}) == 598
        flips = panel(FLIPS, classes, table, GRID-SPAN)
        kept, excluded = selected(classes, table, actual, restricted, flips)
        assert len(excluded) == 217 and len(kept) == 381
        for mask, start in excluded.items():
            witness(start, mask)
        samples = live_minima(directory, primary, flips, classes, table, actual,
                              possible, kept, args.both)
    first = extend({m for a, m in kept}, classes, table)
    for mask, start in first.items():
        witness(start, mask)
    identify(triples, actual, kept, first, primary)
    output = certificate(kept, first, actual, triples, samples)
    if args.export:
        with args.export.open("x") as stream:
            stream.write(output)
    else:
        assert output == CERTIFICATE.read_text()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    main()
