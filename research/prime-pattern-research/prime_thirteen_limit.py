"""Longest possible reach of square clues on any complete 42-bit window."""
from argparse import ArgumentParser
from collections import Counter
from functools import cache, reduce
from math import isqrt
from operator import and_
from pathlib import Path
from subprocess import PIPE, run
from tempfile import TemporaryDirectory

import numpy as np
from flint import ctx, fmpz
from gmpy2 import jacobi

from prime_thirteen_clues import minimum_sets
from prime_thirteen_extra import (
    CELLS, GROUPS, HERE, LOW, PERIOD, START, STEP, YES, cell, count_choices, failures,
    independent, members, pattern_classes, replay, signs, wheel, windows,
)

RECORD = 90_900_316_783
SECOND = 92_006_120_743
PATTERN = 0x3ccd178b36467b93f
OTHERS_BOUND = 36_724_526_887
CERTIFICATE = HERE / "prime_thirteen_limit.csv"
# One ordinary line per mandatory test, chosen by deleting each test
# from the full pattern. Validate each witness before using its constraint.
SINGLES = (
    3_173_144_743, 139_300_327, 343_426_807, 5_401_559_887, 567_052_303,
    27_625_957_063, 593_774_047, 2_914_181_527, 16_658_752_423, 2_168_225_167,
    13_603_104_343, 42_120_146_743, 12_648_971_767, 538_629_103, 50_376_237_103,
    14_784_727, 27_045_126_967, 24_313_509_223, 1_983_305_047,
)


def competitors(binary, live, classes):
    """Any earlier unit witness per pattern suffices, including for shorter lists."""
    witnesses = {}
    for mask in sorted(set(live) - {PATTERN}):
        hit = next((a for a in witnesses if not failures(a) & mask), None)
        if hit is None:
            residues = classes[0]
            if not mask & signs.FLIPS:
                residues = sorted(residues + classes[signs.FLIPS])
            for limit in (600_000_000, OTHERS_BOUND):
                candidates = wheel(binary, residues, mask, limit, cut=997)
                hit = next((a for a in candidates if not failures(a) & mask), None)
                if hit is not None:
                    break
        assert hit is not None and hit != START and 0 < hit <= OTHERS_BOUND < RECORD
        assert not failures(hit) & mask
        witnesses.setdefault(hit, []).append(mask)
    assert sum(map(len, witnesses.values())) == 193
    print("Other patterns, explicit competitors, largest used", 193, len(witnesses), max(witnesses))


def mandatory(classes, table):
    singles = [failures(a) & PATTERN for a in SINGLES]
    assert all(0 < a < RECORD and a != START for a in SINGLES)
    assert len(set(singles)) == 19 and all(m.bit_count() == 1 for m in singles)
    forced = sum(singles)
    assert [m for m in classes if not m & forced] == [0]
    signs.nonunit_checks({forced}, table)
    print("19 forced tests", hex(forced), "covering", sum(len(GROUPS[k]) for k in members(forced)))
    return forced


@cache
def row_losses(row, p):
    return sum(1 << k for k, (i, gap) in enumerate(CELLS)
               if i == row and jacobi(STEP*gap, p) < 0)


def factor_sieve(binary, forced, residues):
    """Filter whole 64-start words. Then factor remaining rows in selective order."""
    starts = wheel(binary, residues, forced, SECOND, cut=3200)
    rows = sorted(range(13), key=lambda i: -sum(CELLS[k][0] == i for k in members(forced)))
    matches = []
    for a in starts:
        lost = 0
        for i in rows:
            for p, _ in fmpz(a+i*STEP).factor():
                lost |= row_losses(i, int(p))
            if lost & forced:
                break
        else:
            assert failures(a) == lost
            matches.append((a, lost))
    print("Wheel survivors excluding original, exact matches", len(starts), len(matches))
    return matches


def trial_sieve(work, forced, residues, table):
    """Progression crossing from 1, then independent divisor tests on 13 rows at once."""
    cells = [GROUPS[k][0] for k in members(forced)]
    assert replay.units(table, cells).tolist() == residues
    assert GROUPS == independent.GROUPS
    needed = replay.required(cells)
    shifted = [word << (12-i) for i, word in enumerate(needed)]
    primes = replay.divisors(isqrt(SECOND+12*STEP))
    assert SECOND*primes[-1] < 1 << 64
    starts = list(independent.candidates(SECOND, residues, shifted, primes, table))
    assert START in starts and all(0 < a <= SECOND for a in starts)
    inputs = [f"{forced & LOW} {forced >> 63} {len(primes)}"]
    inputs.extend(f"{i} {j-i}" for ((i, j), *_) in independent.GROUPS)
    inputs.extend(f"{p} {pow(-STEP, -1, p)} {table[p % PERIOD]}" for p in primes)
    inputs.extend(map(str, starts))
    binary = Path(work)/"trial"
    run(["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
         HERE/"prime_thirteen_limit_check.cpp", "-o", binary], check=True)
    output = run([binary], input="\n".join(inputs)+"\n", text=True, stdout=PIPE, check=True)
    records = [tuple(map(int, line.split())) for line in output.stdout.splitlines()]
    assert (START, 0, 0) in records
    print("Progression survivors including original, exact matches", len(starts), len(records))
    return sorted((a, lo | hi << 63) for a, lo, hi in records if a != START)


def solutions(forced, matches):
    """Minimum hitting sets versus a complete table of permissible deletions."""
    assert len(matches) == 2290 and matches[-1] == (RECORD, failures(RECORD))
    assert not matches[-1][1] & PATTERN
    optional = list(members(PATTERN ^ forced))
    assert len(optional) == 19
    losses = np.array([sum(1 << j for j, k in enumerate(optional) if m >> k & 1)
                       for a, m in matches[:-1]], dtype=np.uint64)
    assert np.bitwise_count(losses).min() == 2
    small = []
    for mask in sorted(set(losses.tolist()), key=int.bit_count):
        if all(mask & s != s for s in small):
            small.append(mask)
    assert Counter(m.bit_count() for m in small) == {2: 31, 3: 16, 4: 7}
    chosen = minimum_sets(np.array(small, dtype=np.uint64), len(optional))
    free, removed, valid = replay.maximum_deletions(len(optional), losses)
    assert free == list(range(19)) and valid == 2905
    assert chosen == sorted(((1 << 19)-1) ^ int(mask) for mask in removed)
    best = [forced | sum(1 << optional[j] for j in members(mask)) for mask in chosen]
    assert len(best) == 24 and all(m.bit_count() == 31 for m in best)
    assert all(all(m & lost for a, lost in matches[:-1]) for m in best)
    assert sum(map(count_choices, best)) == 45_696
    common = reduce(and_, best)
    assert common ^ forced == 1 << cell(8, 1)
    assert GROUPS[cell(8, 1)] == [(8, 1)]
    fourth = [cell(3, j) for j in (1, 2, 4, 5)]
    row = sum(1 << k for k in fourth)
    backgrounds = {m & ~row for m in best}
    assert len(backgrounds) == 6
    assert set(best) == {m | (row ^ (1 << k)) for m in backgrounds for k in fourth}
    assert sorted(map(count_choices, backgrounds)) == [192]*2 + [576]*4
    assert sum(count_choices(row ^ (1 << k)) for k in fourth) == 17
    print("All sets, minimum, test sets, lists, intersection", valid, 31, len(best),
          sum(map(count_choices, best)), common.bit_count())
    return sorted(best)


def product_test(matches, best):
    """A single product on one row. Keep the same winning sign pattern."""
    assert [a for a, lost in matches if not lost & PATTERN] == [RECORD, SECOND]
    # At least one rival has the original twelve signs at a prime row.
    # Multiplicativity then preserves the answer for every column product.
    bad_rows = []
    for start in (RECORD, SECOND):
        bad = []
        for i in range(13):
            q = start+i*STEP
            if not fmpz(q).is_prime():
                bad.append(i+1)
                continue
            for j in range(13):
                if i != j:
                    answer = pow(start+j*STEP, q//2, q) == 1
                    assert answer == ((i, j) in YES)
        bad_rows.append(bad)
    assert bad_rows == [[5, 9, 12], [1, 4, 7, 11, 13]]
    # In row 9 use columns 4 and 10. Their product reduces to -5 D^2.
    q = START+8*STEP
    assert (5_913_571*STEP)**2 % q == (START+3*STEP)*(START+9*STEP) % q
    assert (8, 3) not in YES and (8, 9) not in YES
    assert (RECORD+8*STEP) % 31 == 0 and pow(-5, 15, 31) == 30
    # F is 1 mod 4, and the row multiplier 520 gives F = 1 mod 5.
    assert (472+8*6) % 5 == 0
    passed = [(a, lost) for a, lost in matches if a >= RECORD and all(
        jacobi(-5, int(p)) == 1 for p, _ in fmpz(a+8*STEP).factor())]
    successful = [m for m in best if next(a for a, lost in passed if not m & lost) == SECOND]
    assert successful == best
    print("31-test sets reaching second with one product", len(successful),
          sum(map(count_choices, successful)))


def describe(live, best):
    lost = failures(RECORD)
    missing = [(i+1, j+1) for i, j in YES if lost >> cell(i, j) & 1]
    assert missing == [(5, 8), (5, 11), (12, 1), (12, 6), (12, 9)]
    assert signs.witness(RECORD, PATTERN) == ([5, 9, 12], 5)
    assert sum(len(GROUPS[k]) for k in members(PATTERN)) == 53
    assert live[PATTERN] == [(756748, 472, 1, 21121)]
    print("Winning windows", live[PATTERN], "mismatches", missing)
    rows = ["tests_hex,choices,first_rival,example_row_column"]
    for m in best:
        cells = " ".join(f"{i+1}:{j+1}" for k in members(m) for i, j in [GROUPS[k][0]])
        rows.append(f"{m:017x},{count_choices(m)},{RECORD},{cells}")
    return "\n".join(rows)+"\n"


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--export", type=Path, help="write a new CSV of minimum test sets")
    args = parser.parse_args()
    ctx.threads = 1
    live = windows()
    assert PATTERN in live and PATTERN.bit_count() == 38
    classes = pattern_classes()
    table = np.zeros(PERIOD, dtype=np.uint32)
    for a, value in independent.signs().items():
        table[a] = value
    assert replay.units(table, YES).tolist() == classes[0]
    assert not failures(START) and all(fmpz(START+i*STEP).is_prime() for i in range(13))
    forced = mandatory(classes, table)
    with TemporaryDirectory() as work:
        binary = Path(work)/"copies"
        run(["clang++", "-O3", "-std=c++17", HERE/"prime_thirteen_copies.cpp",
             "-o", binary], check=True)
        competitors(binary, live, classes)
        matches = factor_sieve(binary, forced, classes[0])
        assert matches == trial_sieve(work, forced, classes[0], table)
    best = solutions(forced, [(a, m) for a, m in matches if a <= RECORD])
    product_test(matches, best)
    result = describe(live, best)
    if args.export:
        with args.export.open("x") as stream:
            stream.write(result)
    else:
        assert result == CERTIFICATE.read_text()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    main()
