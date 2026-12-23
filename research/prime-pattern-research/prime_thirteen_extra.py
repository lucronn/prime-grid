"""Certify the range of positive square comparisons on the 13-prime line."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations
from math import gcd
from pathlib import Path
from subprocess import PIPE, run
from tempfile import TemporaryDirectory

import numpy as np
from flint import ctx, fmpz
from gmpy2 import jacobi

import prime_thirteen_extra_check as independent
import prime_thirteen_signs as signs
from prime_thirteen_clues import (
    CELLS, HERE, PERIOD, SMALL, START, STEP, YES, cell, members, pattern_classes,
)
from prime_thirteen_reach import GROUPS, LOW, replay
from prime_thirteen_signs import BEST, FIRST, count_choices

ALLOWED = 0x3b324a8b39a8797df
LIMIT = 4_053_834_823
NEXT = 1_643_620_663
CERTIFICATE = HERE / "prime_thirteen_extra.csv"
# A few more ordinary starts from an initial enumeration. They are only
# constraints. Recompute their actual failures before including them.
WITNESSES = (
    27_760_087, 215_066_647, 224_834_263, 401_736_943, 1_236_051_463,
    1_488_287_167, 1_530_731_887, 4_227_858_127, 4_309_261_687, 4_375_355_143,
    4_617_036_007,
)


def windows():
    live = defaultdict(list)
    for rank, d, common, depth in signs.windows():
        if depth != 42:
            continue
        for direction in (1, -1):
            allowed = signs.sign_mask(d, direction, common)
            live[allowed].append((rank, d, direction, pow(common, signs.fermat.N, STEP)))
    assert len(live) == 194 and sum(map(len, live.values())) == 224
    assert [w[1:] for w in live[ALLOWED]] == [(476, 1, 21121)]*2
    return live


@cache
def failures(a):
    """Test each actual column at every prime divisor, including the large ones."""
    assert a > 0 and gcd(a, STEP) == 1
    terms = [a+i*STEP for i in range(13)]
    divisors = [[int(p) for p, _ in fmpz(t).factor()] for t in terms]
    bad = {(i, j) for i, j in YES
           if any(pow(terms[j], p//2, p) != 1 for p in divisors[i])}
    mask = sum(1 << k for k, group in enumerate(GROUPS) if group[0] in bad)
    assert bad == {pair for k in members(mask) for pair in GROUPS[k]}
    return mask


def proof_rows(classes):
    """A small subset of exact unit rivals suffices to bound every search."""
    table = np.zeros(PERIOD, dtype=np.uint32)
    for a in np.flatnonzero(np.gcd(np.arange(PERIOD), STEP) == 1):
        table[a] = replay.positive_mask(int(a))
    assert replay.units(table, YES).tolist() == classes[0]
    records = []
    for code in (0, signs.FLIPS):
        for block in range(0, LIMIT//PERIOD+1, 4000):
            end = min(LIMIT, (block+4000)*PERIOD-1)
            data = signs.panel(code, classes, table, end, first_block=block)
            small = np.bitwise_count(data[:, 1:]).sum(axis=1) <= 18
            records.append(data[small])
            del data
    assert sum(map(len, records)) == 225_908
    extra = [(a, failures(a) & LOW, failures(a) >> 63) for a in WITNESSES]
    assert all(a != START and a > 0 for a in WITNESSES)
    records.append(np.array(extra, dtype=np.uint64))
    return np.concatenate(records)


def verify_domain(mask, classes):
    """Rule out nonunits simultaneously for all choices of equivalent cells."""
    for p in SMALL:
        covers = {CELLS[k][0] % p for k in members(mask)
                  if all((j-i) % p for i, j in GROUPS[k])}
        assert covers == set(range(p))
    assert [code for code in classes if not code & mask] == [0]


def wheel(binary, residues, mask, last, cut=2048):
    """Leave only starts that pass every selected cell at the small primes."""
    lines = [f"1 {last} {len(residues)} 2", " ".join(map(str, residues))]
    tests = [CELLS[k] for k in members(mask)]
    for p in replay.divisors(cut):
        rows = {i for i, d in tests if jacobi(d*STEP, p) < 0}
        lines.append(f"{p} {sum(1 << i for i in rows)}")
    out = run([binary], input="\n".join(lines)+"\n", text=True, check=True,
              stdout=PIPE, stderr=PIPE)
    starts = sorted(map(int, out.stdout.split()))
    assert START in starts and len(starts) == len(set(starts))
    return [a for a in starts if a != START]


def ordinary(binary, classes, mask, last):
    """The wheel sieve and the independent progression sieve must agree exactly."""
    verify_domain(mask, classes)
    starts = wheel(binary, classes[0], mask, last)
    exact = [(a, failures(a)) for a in starts if not failures(a) & mask]
    assert exact == independent.check(last, selected=mask)
    return exact


def extensions(hits):
    """First rival for every subset of the 17 optional tests, in two ways."""
    keys = list(members(ALLOWED ^ BEST))
    assert len(keys) == 17 and not BEST & ~ALLOWED and len(hits) == 21
    assert hits[0][0] == FIRST and hits[-1][0] == LIMIT
    assert not hits[-1][1] & ALLOWED
    first = np.full(1 << len(keys), LIMIT + 1, dtype=np.int64)
    for a, lost in hits:
        index = sum(1 << j for j, k in enumerate(keys) if lost & (1 << k))
        first[index] = min(a, first[index])
    # Minimum across submasks of the complement of selected tests.
    for bit in range(len(keys)):
        blocks = first.reshape(-1, 2, 1 << bit)
        np.minimum(blocks[:, 1], blocks[:, 0], out=blocks[:, 1])
    first = first[::-1]
    best = []
    for size in range(len(keys)+1):
        top, ties = 0, []
        for group in combinations(range(len(keys)), size):
            extra = sum(1 << keys[j] for j in group)
            a = next(a for a, lost in hits if not lost & extra)
            assert a == first[sum(1 << j for j in group)]
            if a > top:
                top, ties = a, []
            if a == top:
                ties.append(extra)
        if size <= 5:
            best.append((top, ties))
            print("Extra, best, ties, added cell choices", size, top, len(ties),
                  sum(map(count_choices, ties)))
    assert [a for a, ties in best] == [
        FIRST, NEXT, 2_279_297_023, 2_966_098_903, 3_306_088_327, LIMIT]
    assert [len(ties) for a, ties in best] == [1, 2, 1, 2, 6, 6]
    assert set(best[1][1]) == {1 << cell(2, 9), 1 << cell(8, 11)}
    assert best[2][1] == [(1 << cell(5, 3)) | (1 << cell(8, 11))]
    assert pow(1_336_655, 2, START+8*STEP) == (START+11*STEP) % (START+8*STEP)
    for (start, _), p in zip(hits[:2], (547, 2161), strict=True):
        assert (start+8*STEP) % p == 0 and pow(3*STEP, p//2, p) == p-1
    assert (NEXT+5*STEP) % 167 == 0 and pow(-2*STEP, 83, 167) == 166
    assert signs.witness(NEXT, BEST) == ([6, 13], 5)
    print("All extension ranges", sorted(Counter(first.tolist()).items()))
    paths = [()]
    for _, ties in best[1:]:
        paths = [path + (m,) for path in paths for m in ties if not path or path[-1] & m == path[-1]]
    orders = [tuple((a ^ b).bit_length()-1 for a, b in zip((0,)+path, path)) for path in paths]
    assert sorted(orders) == [(47, 27, 23, k, 61) for k in (12, 36, 53)]

    # An elementary lower bound: these five distinct lines miss disjoint
    # sets of allowed tests. Each requires its own added comparison.
    constraints = dict(hits)
    rows = [2_183_298_703, 2_663_280_343, NEXT, 2_966_098_903, 3_306_088_327]
    used = 0
    for a in rows:
        requirement = constraints[a] & ALLOWED
        assert requirement and not requirement & used
        used |= requirement
        print("Disjoint witness", a, list(members(requirement)))
    assert constraints[3_461_823_847] & ALLOWED & used == 1 << cell(11, 8)
    return best


def optimal(work, binary, classes, live, data):
    """Use threshold feasibility for an upper bound, then check every tie."""
    results = {}
    for budget, cutoff, fixed, count, lists in (
        (20, FIRST, False, 1, 54),
        (21, NEXT, False, 5, 198),
        (22, 2_663_280_343, True, 1, 72),
        (22, 2_708_733_823, False, 6, 384),
        (23, LIMIT, True, 3, 162),
        (23, 4_668_696_343, False, 1, 96),
    ):
        rows = data[data[:, 0] < cutoff]
        patterns = [ALLOWED] if fixed else sorted(live)
        queries = [(mask, budget) for mask in patterns]
        print("Budget, first rival, fixed, constraints", budget, cutoff, fixed, len(rows))
        candidates = signs.search(work, rows, queries, True)
        assert candidates == signs.search(work, rows, queries, False)
        assert len(candidates) == count and len({m for a, m in candidates}) == count
        assert sum(count_choices(m) for a, m in candidates) == lists
        for a, m in sorted(candidates):
            assert m.bit_count() == budget and not m & ~a
            print("Test set, windows, choices", hex(m), live[a], count_choices(m))
            if m != BEST:
                assert ordinary(binary, classes, m, cutoff) == [(cutoff, failures(cutoff))]
            else:
                assert cutoff == FIRST
            signs.witness(cutoff, m)
        results[budget, fixed] = (cutoff, sorted(candidates))
    # Which global optima at consecutive sizes can be attained by adding one test?
    for size, expected in ((20, 2), (21, 1), (22, 0)):
        links = [(m, n) for a, m in results[size, False][1]
                 for b, n in results[size+1, False][1] if m & n == m]
        assert len(links) == expected
        print("Nested test sets", size, [(hex(m), list(members(m ^ n))) for m, n in links])
    for size, d in ((22, 460), (23, 466)):
        assert all(live[a] == [(214030, d, 1, 26581)] for a, m in results[size, False][1])
    return results


def certificate(best, results, live):
    rows = ["scope,width,first_rival,tests_hex,choices,windows,example_row_column"]
    def record(scope, start, mask, allowed):
        pairs = [GROUPS[k][0] for k in members(mask)]
        cells = " ".join(f"{i+1}:{j+1}" for i, j in pairs)
        windows = " ".join(f"{r}/{d}/{direction}/{power}" for r, d, direction, power in live[allowed])
        rows.append(f"{scope},{len(pairs)},{start},{mask:017x},{count_choices(mask)},{windows},{cells}")
    for a, ties in best:
        for extra in ties:
            record("extend", a, BEST | extra, ALLOWED)
    for (_, fixed), (a, matches) in results.items():
        for allowed, mask in matches:
            record("same_windows" if fixed else "all_windows", a, mask, allowed)
    return "\n".join(rows)+"\n"


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--export", type=Path, help="write a new copy of the optimum lists")
    args = parser.parse_args()
    ctx.threads = 1
    assert all(fmpz(START+i*STEP).is_prime() for i in range(13))
    assert failures(START) == 0 and ALLOWED.bit_count() == 37
    assert sum(len(GROUPS[k]) for k in members(ALLOWED)) == 47
    live = windows()
    classes = pattern_classes()
    with TemporaryDirectory() as work:
        binary = Path(work)/"copies"
        run(["clang++", "-O3", "-std=c++17", HERE/"prime_thirteen_copies.cpp",
             "-o", binary], check=True)
        hits = ordinary(binary, classes, BEST, LIMIT)
        best = extensions(hits)
        results = optimal(work, binary, classes, live, proof_rows(classes))
    text = certificate(best, results, live)
    if args.export:
        with args.export.open("x") as stream:
            stream.write(text)
    else:
        assert text == CERTIFICATE.read_text()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    main()
