"""Check the prime-grid shift, native radix-159 squares and discovery cost."""
from argparse import ArgumentParser
from math import ceil, exp, gcd, log, log1p, prod
from pathlib import Path
from subprocess import check_output, run
from tempfile import TemporaryDirectory

import numpy as np
from flint import arb, ctx, fmpz

from grid_heritage_adaptive import (D, FIRST, STOP, W, marked_product, verify,
                                    verify_checkpoint)
from grid_heritage_density import LIMIT, active, candidates, orbit

YEAR = 365*86_400
BENCH = FIRST+1


def grid_check():
    """Reuse the installed worker and extend the two signed progressions."""
    from grid_census_diagonal import GAP, holdout, predict_shift, scan
    from grid_full_score import EXTRA, LENGTH, SOURCE, STEP, labels, pair_stats, panel, strike

    best = scan("down", SOURCE, max_span=150)
    assert best["to"]-SOURCE == predict_shift(SOURCE) == GAP == 2310
    assert (best["count"], best["span"]) == (60_179, 150)
    first = 245_761
    lines, target, source, groups = panel(first)
    chosen = labels(source)
    budget = int(chosen.sum())
    inverses = [(p, pow(STEP, -1, p)) for p in EXTRA]
    deeper = np.concatenate([strike(b, inverses)[idx] for _, b, idx in lines])
    order = np.random.default_rng(2310).permutation(len(target))
    sieved = order[deeper[order]][:budget]
    actual = labels(target)
    assert len(sieved) == budget and deeper[actual].all()
    fresh = pair_stats(groups, chosen, actual)
    assert (fresh.eligible, budget, fresh.positives, fresh.hits) == (165_922, 85_671, 85_818, 44_213)
    assert (deeper.sum(), actual[sieved].sum()) == (140_291, 52_413)
    print("Sieve eligible, hits, uniform expectation", deeper.sum(), actual[sieved].sum(),
          budget*actual.mean())
    _, backup = holdout(SOURCE, first, first+LENGTH-1)
    assert (fresh.eligible, fresh.hits, fresh.picks, fresh.positives) == (
        backup.eligible, backup.hits, backup.picks, backup.positives)
    assert abs(fresh.expected-backup.expected) < 1e-7

    # For the prize grid these flags mean only that the small-divisor screen passed.
    live = np.ones(STOP-FIRST, dtype=bool)
    qs = candidates(D, LIMIT)
    assert sum(orbit(W, q, live) for q in qs if active(W, q)) == 355_150
    assert live.sum() == 8_040_537 and live[BENCH-FIRST]
    left, right = live[:-GAP], live[GAP:]
    both = int((left & right).sum())
    assert (left.sum(), right.sum(), both) == (8_038_332, 8_038_309, 7_704_748)
    print("Shift in t, pairs, passes at both ends, product of marginal rates times pairs",
          GAP, len(left), both, left.mean()*right.sum())


def constants():
    primes = [2**57-k*2**22+1 for k in (14, 88, 109, 205, 248, 298)]
    for p, g in zip(primes, (5, 3, 3, 3, 7, 3)):
        assert fmpz(p).is_prime() and pow(g, (p-1)//2, p) == p-1
        assert (p-1) % (2*D) == 0
    q = prod(primes)
    low, high = W*FIRST**2, W*(STOP-1)**2
    assert 2**158 < low <= high < 2**159
    assert q//min(primes)//low < 2**127 and q//low**2 < 2**26
    assert 4*D*high**2*1000 < 151*3*q
    assert sum(2**57-p for p in primes)*10**7 < 2**57
    assert (6*2**57*2**127 + 6*high + 6*2**26) < (2**32-6)*low
    print("CRT bits, largest coefficient / Q, rounding error bound",
          q.bit_length(), 4*D*high**2/(3*q), sum(2**57-p for p in primes)/2**57)
    eligible = candidates(D, LIMIT)
    m = 2_147_483_629
    assert fmpz(m).is_prime() and (m-1)//2 > D
    for t in (FIRST, BENCH):
        b = W*t*t
        assert len(eligible) == 96 and all(pow(b, D, p) != p-1 for p in eligible)
        assert b % m and pow(b, D, m) != m-1
        assert all(pow(b, (m-1)//int(p), m) != 1 for p, _ in fmpz(m-1).factor())


def order_proof(b, degree):
    """Independent Lucas criterion with a possibly different witness for each p."""
    n = b**degree+1
    factors = fmpz(b).factor()
    assert prod(int(p)**e for p, e in factors) == b
    for p, _ in factors:
        assert p.is_prime()
        for a in range(3, 64):
            x = pow(a, (n-1)//int(p), n)
            if gcd(x-1, n) == 1 and pow(x, int(p), n) == 1:
                break
        else:
            raise AssertionError("unconfirmed reduced prime")


def checkpoints(rows):
    cases = [(FIRST, 32, 30), (BENCH, 32, 30), (STOP-1, 32, 30),
             (41_974_840, 8, 6), (41_975_366, 16, 14), (41_975_366, 16, 10)]
    assert len(rows) == len(cases)
    for line, (t, degree, power) in zip(rows, cases):
        tag, label, d, k, value = line.split()
        assert tag == "checkpoint" and (int(label), int(d), int(k)) == (t, degree, power)
        b = W*t*t
        n = b**degree+1
        z = int(value, 16)
        assert z == pow(3, b**power, n)
        if power != degree-2:
            assert verify_checkpoint(b, degree, z, power, 2)
            assert not verify_checkpoint(b, degree, 1, power, 2)
            continue
        passed = degree in (8, 16)
        assert verify(b, degree, 3) == passed
        assert (marked_product(b, n, z, 2, early=True) == b) == passed
        if passed:
            order_proof(b, degree)
        else:
            assert gcd(3, n) == 1 and pow(z, b*b, n) != 1
    print("Six complete powers agreed, three composites, two certified primes, one standalone check")


def native(folder, full, sanitize):
    source = Path(__file__).with_suffix(".cpp")
    binary = Path(folder)/"transform"
    prefix = Path("/opt/homebrew/opt/gmp")
    flags = ["-O1", "-fsanitize=address,undefined", "-fno-sanitize-recover=all"] if sanitize else ["-O3"]
    run(["rtk", "proxy", "clang++", "-std=c++17", "-Wall", "-Wextra", "-Wpedantic",
         "-Werror", *flags, "-isystem", prefix/"include", "-L", prefix/"lib",
         source, "-lgmpxx", "-lgmp", "-o", binary], check=True)
    output = check_output([binary, *(["--full"] if full else [])], text=True).splitlines()
    assert output[0] == "Checked full-radix reduced updates 280"
    print(output[0])
    benchmarks = [BENCH, FIRST] if full else [BENCH]
    checkpoints(output[1:-len(benchmarks)])
    times = {}
    for label, row in zip(benchmarks, output[-len(benchmarks):]):
        tag, degree, t, setup, tiled, first, second = row.split()
        assert tag == "timings" and int(degree) == (D if full else 1 << 14) and int(t) == label
        print("Degree, t, setup, periodic, dense x3, dense x1 (CPU s)", *row.split()[1:])
        pair = float(first)+float(second)
        print("Dense pair including setup (CPU s)", float(setup)+pair)
        times[label] = pair/2
    return times


def cost(times):
    from grid_census import checked_ms

    measured = checked_ms()["checked_ms"]/1000
    print("Archived direct schedule in T4-years", 780_061_285_122_904*measured/YEAR)
    eligible = candidates(D, 1 << 40)
    assert all(pow(W*FIRST**2, D, q) != q-1 for q in eligible)
    hits = [q for q in eligible if pow(W*BENCH**2, D, q) == q-1]
    assert hits and hits[0] == 1_040_837_509_121
    print("Benchmark t, first divisor", BENCH, hits[0])
    beyond = [q for q in eligible if q > LIMIT and active(W, q)]
    retention = prod(1-2*D/q for q in beyond)
    assert len(beyond) == 9_732
    print("Complete-period retention factor", retention)
    # An illustrative model. The continuation beyond the computed primes is unknown.
    numerator = exp(float(arb.const_euler()))*log(2**40)*retention
    print("Model for the original 2^32 screen, using interval endpoint sizes")
    for t in (FIRST, STOP-1):
        b = W*t*t
        steps = int(((D-2)*arb(b).log()/arb(2).log()).floor().unique_fmpz())
        probability = numerator/(D*log(b))
        tests = ceil(-log(2)/log1p(-probability))
        allowance = YEAR/tests
        write_time = steps*D*24/320e9
        print("t, steps, modeled hit rate, tests for half, s/test, ns/step",
              t, steps, probability, tests, allowance, 1e9*allowance/steps)
        print("CPU years/test, projected T4 years at Mersenne speed, one-write s/test and years",
              steps*times[FIRST]/YEAR, steps*measured/allowance,
              write_time, write_time/allowance)


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    parser = ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--full", action="store_true", help="check both prize-size kernels and estimate costs")
    mode.add_argument("--sanitize", action="store_true", help="run the reduced checks with ASan and UBSan")
    parser.add_argument("--grid", action="store_true", help="also rerun the installed viewer and fresh rows")
    args = parser.parse_args()
    ctx.prec = 160
    ctx.threads = 1
    if args.grid:
        grid_check()
    constants()
    with TemporaryDirectory() as folder:
        times = native(folder, args.full, args.sanitize)
        if args.full:
            import grid_affine_word_split as split

            old = split.compile_square(folder)
            split.exact_chain(old, 1 << 24, 913408, 32, 23, [3, 1])
            cost(times)


if __name__ == "__main__":
    main()
