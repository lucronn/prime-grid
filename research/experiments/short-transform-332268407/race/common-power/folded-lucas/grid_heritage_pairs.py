"""Check the viewer, measure unique shared exclusions and bound a feedback model."""
from argparse import ArgumentParser
from collections import Counter
from filecmp import cmp
from itertools import product
from math import ceil, expm1, isqrt, log, log1p, prod
from pathlib import Path
from subprocess import check_output, run
from tempfile import TemporaryDirectory

import numpy as np
from flint import arb, ctx, fmpz

from grid_census import YEAR, checked_ms
from grid_census_diagonal import holdout, predict_shift, recount, scan
from grid_full_score import (EXTRA, LENGTH, SOURCE, STEP, TEST_START, fit, labels,
                             pair_stats, panel, predict, strike)
from grid_heritage_supply import H, LIMIT, S, SURVIVORS
from grid_strip_holdout import small_primes

REMAINING = 6_932_549


def compile_checker(folder):
    code = Path(__file__).with_name("grid_record_gfn_sieve_check.cpp").read_text()
    # Share only modular arithmetic, square roots and the rolling checksum.
    header = (code[:code.index("constexpr u32 limit")]
              + code[code.index("u32 product"):code.index("struct Strike")]
              + code[code.index("struct Totals"):code.index("int main()")])
    (folder / "tonelli.hpp").write_text(header)
    binary = folder / "check"
    run(["clang++", "-O3", "-std=c++17", "-Wall", "-Wextra", "-Wpedantic", "-I",
         folder, Path(__file__).with_suffix(".cpp"), "-o", binary], check=True)
    return binary


def fresh_viewer():
    best = scan("down", SOURCE, max_span=150)
    assert (best["count"], best["span"]) == (60_179, 150)
    assert best["to"]-SOURCE == predict_shift(SOURCE) == 2_310
    recount(SOURCE, 2_310)
    _, training, _, _ = panel(TEST_START-LENGTH)
    weights = fit(training, labels(training))
    first = TEST_START + LENGTH
    lines, target, source, groups = panel(first)
    assert training.max() < min(source.min(), target.min())
    # Fix every decision before reading any of the new target primality flags.
    ties = np.random.default_rng(2310).permutation(len(target))
    chosen = labels(source)
    budget = int(chosen.sum())
    inverses = [(p, pow(STEP, -1, p)) for p in EXTRA]
    deeper = np.concatenate([strike(b, inverses)[indices] for _, b, indices in lines])
    order = np.argsort(ties)
    sieved = order[deeper[order]][:budget]
    score = np.lexsort((ties, -predict(target, weights)))[:budget]
    assert len(sieved) == len(score) == budget
    actual = labels(target)
    assert deeper[actual].all()
    new = pair_stats(groups, chosen, actual)
    assert (new.eligible, new.picks, new.positives, new.hits) == (165_723, 85_865, 85_902, 44_522)
    assert (deeper.sum(), actual[score].sum(), actual[sieved].sum()) == (140_391, 44_595, 52_532)
    print("Budget, uniform mean, shift, fitted, sieve, uniform mean after sieve",
          budget, budget*actual.mean(), new.hits, actual[score].sum(),
          actual[sieved].sum(), budget*actual[deeper].mean())
    _, backup = holdout(SOURCE, first, first+LENGTH-1, check_direct=True)
    assert (new.eligible, new.hits, new.picks, new.positives) == (
        backup.eligible, backup.hits, backup.picks, backup.positives)
    assert abs(new.expected-backup.expected) < 1e-7


def validate(pairs):
    bins = Counter()
    last = LIMIT
    ends = set()
    with pairs.open() as rows:
        assert next(rows).strip() == "q,v1,v2,live1,live2"
        for row in rows:
            q, v, w, left, right = map(int, row.split(","))
            assert last < q < 2*LIMIT and q % 8 == 1 and fmpz(q).is_prime()
            last = q
            assert 0 < v < w < LIMIT and v % 6 in (1, 5) and w % 6 in (1, 5)
            a = (pow(2, S, q)-1)*pow(2, H, q) % q
            assert pow(a*v, 4, q) == pow(a*w, 4, q) == q-1
            partner = a*a*v**3 % q
            assert w == (partner if partner % 2 else q-partner)
            assert pow(a*(w-v), 2, q) in (2, q-2)
            m, rest = divmod(v*v + w*w, 2*q)
            assert not rest and 0 < m < q and m % 4 == 1 and m % 3 == q % 3
            bins[left+right, m % 12] += 1
            if left and right:
                ends.update((v, w))
    print("Live endpoints and cofactor class", sorted(bins.items()), "distinct", len(ends))
    assert len(ends) == 20_264
    assert [bins[k, 1]+bins[k, 5] for k in range(3)] == [275_169, 106_039, 10_145]


def projections(before, after):
    steps = 4*(S+H)-1
    t4 = checked_ms()["checked_ms"]*steps/1000
    for n, product in [(SURVIVORS, before), (REMAINING, after)]:
        rate = product/(332_192_866*log(2))
        tests = ceil(-log(2)/log1p(-rate))
        assert tests == (4_788_162 if n == SURVIVORS else 4_617_158)
        print("Survivors, probability, tests, proxy years, whole list, 14",
              n, rate, tests, tests*t4/YEAR, -expm1(n*log1p(-rate)), -expm1(14*log1p(-rate)))
    print("Exact prime fraction multiplier if nonzero", SURVIVORS / REMAINING)


def feedback(next_q, units):
    mu = arb(4)*REMAINING*(REMAINING-1)/(2*(2*LIMIT))
    ceiling = (arb(units)/2**50 + mu*4/(next_q-5)).exp()
    assert ceiling < arb("1.059679")
    print("Mean report count bound, expected lift bound", mu, ceiling)


def check_ceiling(next_q, units):
    # Independent odd-only prime enumeration, using no 8j+1 strike table.
    trial = [(p, (p+1)//2) for p in small_primes(isqrt(next_q)) if p > 2]
    count = total = 0
    for first in range(2*LIMIT+1, next_q, 1<<23):
        stop = min(next_q, first+(1<<23))
        prime = np.ones((stop-first)//2, dtype=bool)
        for p, inverse in trial:
            prime[-first*inverse % p::p] = False
        q = first + 8*np.flatnonzero(prime[::4])
        count += len(q)
        total += int(((4*2**50 + q-6)//(q-5)).sum())
    assert count == REMAINING-1 and total == units
    assert next_q % 8 == 1 and fmpz(next_q).is_prime()


def small_feedback():
    # Enumerate every local coefficient and group by the actual revealed pair.
    values = [v for v in range(1, 32) if v % 6 in (1, 5)]
    trials = [73, 89, 97, 113]
    tables = []
    for q in trials:
        table = {}
        for a in range(1, q):
            hits = tuple(v for v in values if pow(a*v, 4, q) == q-1)
            assert len(hits) <= 2
            report = hits if len(hits) == 2 else ()
            if report not in table:
                table[report] = Counter()
            table[report].update(v for v in values if v not in hits)
        for v in values:
            assert sum(row[v] for row in table.values()) == q-5
        tables.append(table)
    adaptive = 0
    for rows in product(*(table.values() for table in tables)):
        adaptive += max(prod(row[v] for row in rows) for v in values)
    fixed = prod(q-5 for q in trials)
    assert (fixed, adaptive) == (56_754_432, 62_925_568)
    print("Small panel, assignments, reports, fixed, best, ratio",
          prod(q-1 for q in trials), prod(map(len, tables)), fixed, adaptive, adaptive/fixed)


def main():
    parser = ArgumentParser()
    parser.add_argument("--pairs", type=Path, help="Compare against an existing bands CSV")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    ctx.prec = 128
    fresh_viewer()
    small_feedback()
    with TemporaryDirectory() as temp:
        folder = Path(temp)
        binary = compile_checker(folder)
        path = folder / "independent.csv"
        output = check_output([binary, path], text=True)
        print(output, end="")
        if args.pairs is not None:
            assert cmp(path, args.pairs, shallow=False)
            print("Every pair and both flags matched the bands CSV")
        validate(path)
    counts, products, ceiling = output.splitlines()
    assert counts == "single_only 236879 pair_only 19620 both 644 extra 9807"
    projections(*map(float, products.split()[1:]))
    next_q, units = map(int, ceiling.split()[1:])
    assert (next_q, units) == (824_982_017, 63_309_113_269_215)
    check_ceiling(next_q, units)
    feedback(next_q, units)


if __name__ == "__main__":
    main()
