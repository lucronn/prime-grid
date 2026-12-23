"""Use the periods of a repeated grid move to retain small-prime exclusions."""
from collections import Counter
import csv
from math import log1p
from sys import argv
from time import process_time

from flint import ctx, fmpz
import numpy as np

from grid_record_ternary_insertion import (K, LIMIT, SOURCE, seven_cycle, size_check,
                                           source_grid, trial)
from grid_record_ternary_words import block, power
from grid_strip_holdout import small_primes
from mersenne_grid_selection import GRID, LAST, WIDTH

SELECT = 8191
NEXT = 1048575
ALIGNED = 169513344
SAMPLES = (23, 25, 27, 29, 31)


def rotation_order(p):
    """Order of G/2 on the sphere, including the ramified prime 7."""
    a = block((1,), p)
    order = 7 if p == 7 else p-(1 if p % 7 in (1, 2, 4) else -1)
    identity = np.eye(3, dtype=np.int64)
    assert np.array_equal(power(a, order, p), identity)
    for r, _ in fmpz(order).factor():
        r = int(r)
        while order % r == 0 and np.array_equal(power(a, order//r, p), identity):
            order //= r
    return order


def blocked_fraction(p):
    """Fraction of points on the finite sphere having N=0 mod p."""
    chi = 1 if p % 3 == 1 else -1
    return 2*(p+chi*(p-1))/(p*(p+chi))


def choose():
    low, high = 166096460, 172187000
    step = 7*16
    options = np.arange(((low+step-1)//step)*step, high+1, step, dtype=np.int64)
    options = options[[bool(fmpz(SOURCE+2*int(k)-2).is_prime()) for k in options]]
    assert len(options) == 6515
    score = np.zeros(len(options))
    inherited = {K: [], ALIGNED: []}
    for p in small_primes(LIMIT):
        if p % 8 not in (1, 7):
            continue
        order = rotation_order(p)
        if p <= SELECT:
            score[options % order == 0] -= log1p(-blocked_fraction(p))
        for k in inherited:
            if k % order == 0:
                inherited[k].append(p)
    best = int(options[score.argmax()])
    assert best == ALIGNED and np.sort(score)[-1]-np.sort(score)[-2] > 0.01
    assert [len(inherited[k]) for k in (K, ALIGNED)] == [11, 139]
    print("Choices, best k, E, inherited checks",
          len(options), best, SOURCE+2*best, len(inherited[K]), len(inherited[best]))
    return inherited


def append_keys(points):
    # Three integer z values before normalizing, at lengths 0, 1, 2.
    return np.array([(z, x+3*y, 2*z+3*x-3*y) for x, y, z in points], np.int64)


def patterns():
    points, marks = source_grid()
    grid = seven_cycle(points)[marks]
    result = Counter(tuple(np.flatnonzero(row).tolist()) for row in grid)
    assert len(result) == 15 and sum(result.values()) == 803
    states = set()
    for x in range(7):
        for y in range(7):
            for z in range(7):
                if z*z % 7 != 1 and (x*x+3*y*y+z*z) % 7 == 1:
                    states.add((x, y, z))
    assert len(states) == 30
    assert Counter(tuple(j for j in range(7)
                         if (z+4*(3*x+5*y)*j-(x+y+z)*j*j)**2 % 7 == 1)
                   for x, y, z in states) == {pat: 2 for pat in result}
    return result


def scaled():
    """At manageable sizes, count actual primes both before and after screening."""
    e = 29
    points, marks = source_grid(e)
    chosen = [v for v, marked in zip(points, marks, strict=True) if marked]
    keys = append_keys(chosen)
    totals = np.zeros((3, 3), np.int64)
    seen = set()
    for center in range(21, 57, 7):
        for i, k in enumerate((center-2, center, center+2)):
            factors = trial(keys, e, k)
            states = chosen
            for _ in range(k):
                states = [(2*z, x-y, x+3*y) for x, y, z in states]
            values = [(1 << (e+2*k))-z*z for x, y, z in states]
            assert min(values) > LIMIT and not seen.intersection(values)
            seen.update(values)
            primes = [bool(fmpz(n).is_prime()) for n in values]
            for n, prime, p in zip(values, primes, factors.tolist(), strict=True):
                if p:
                    assert not prime and n % p == 0
            totals[i] += [len(values), int((factors == 0).sum()), sum(primes)]
    assert len(seen) == 26046
    assert totals.tolist() == [[8682, 1170, 332], [8682, 2876, 803], [8682, 1238, 337]]
    print("Small exact tests, starts, survivors, primes", totals.tolist())
    return totals


def export_candidates(candidates):
    """Save compact exact inputs so each survivor can be reconstructed."""
    assert len(candidates) == 1305
    output = GRID.with_name("Seven-step candidates.csv")
    with output.open("w", newline="") as file:
        writer = csv.writer(file)
        writer.writerow(["source_prime", "grid_column", "grid_row", "source_exponent",
                         "start_x", "start_y", "start_z", "plus_steps", "target_exponent",
                         "trial_division_through"])
        for e, (x, y, z) in candidates:
            n = (1 << e)-z*z
            row, column = divmod(LAST-n, WIDTH)
            assert n == x*x+3*y*y
            writer.writerow([n, column, row, e, x, y, z, ALIGNED, e+2*ALIGNED, NEXT])
    print(output)


def compare(export=False):
    inherited = choose()
    summary = []
    candidates = []
    for e in SAMPLES:
        points, marks = source_grid(e)
        chosen = [point for point, marked in zip(points, marks, strict=True) if marked]
        sources = {(1 << e)-z*z for x, y, z in chosen}
        assert not sources.intersection(inherited[K]+inherited[ALIGNED])
        keys = append_keys(chosen)
        counts = []
        for k in (K, ALIGNED):
            _, _, digits = size_check(keys, e, k)
            first = trial(keys, e, k)
            assert not set(first).intersection(inherited[k])
            remaining = keys[first == 0]
            later = trial(remaining, e, k, LIMIT+1, NEXT)
            if export and k == ALIGNED:
                selected = np.flatnonzero(first == 0)[later == 0]
                candidates.extend((e, chosen[i]) for i in selected)
            counts.extend((len(remaining), int((later == 0).sum())))
            print("e, k, min digits, survivors through each cutoff",
                  e, k, int(digits.floor().unique_fmpz())+1, *counts[-2:])
        summary.append((e, len(keys), *counts))
        if e == SOURCE:
            for k in (K, ALIGNED):
                all_paths = trial(append_keys(points), e, k)
                assert (all_paths == 0).sum() == {K: 727, ALIGNED: 728}[k]
                print("All 4,096 sources, k and survivors", k, int((all_paths == 0).sum()))
    assert np.array(summary)[:, 1:].sum(axis=0).tolist() == [3308, 433, 337, 1654, 1305]
    print("Summary", summary)
    print("Totals", np.array(summary)[:, 1:].sum(axis=0).tolist())
    if export:
        export_candidates(candidates)
    return summary


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = process_time()
    print("Seven-step signatures", patterns())
    compare(export="--export" in argv)
    scaled()
    print("CPU seconds", round(process_time()-start, 3))
