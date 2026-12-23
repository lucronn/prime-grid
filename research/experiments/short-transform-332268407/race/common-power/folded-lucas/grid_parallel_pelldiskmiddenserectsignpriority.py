"""Yield-ordered trial sieve on the fixed-sign sixth cyclotomic grid."""

import argparse
import gzip
import resource
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from math import exp, expm1, fsum, log, log1p
from pathlib import Path
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz
from gmpy2 import powmod

from grid_parallel_pelldiskmiddenserectsign import (
    END,
    FIRST,
    INITIAL,
    MASK,
    ROWS,
    A,
    D,
    M,
    native,
    native_bytes,
)
from grid_parallel_pelldiskmiddenserectsigncontext import actual_contacts, test_primes
from grid_parallel_pelldiskmiddenserectsignyield import check_pivot, survival_error

LOG = Path(__file__).with_suffix(".gz")
SOURCE = LOG.with_suffix(".cpp")
WIDTH = END - FIRST
K0 = ((1 << 40) - 1) // M
K = ((1 << 42) - 1) // M
KH = ((1 << 43) - 1) // M
assert KH == 2 * K


def old_grid():
    data = MASK.read_bytes()
    assert (
        sha256(data).hexdigest()
        == "b91904402307ce3e250b42dfc2973064056744caf1ce4cc540fa3f0274f7339f"
    )
    grid = np.unpackbits(np.frombuffer(data, np.uint8), bitorder="little")
    assert len(grid) == WIDTH * len(ROWS) and int(grid.sum()) == 4_734_622
    return grid


def digest(grid):
    return sha256(np.packbits(grid, bitorder="little").tobytes()).hexdigest()


def load(rebuild=False):
    raw = gzip.decompress(LOG.read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "3ab7ee5f9fb9e536ee511f3bbdcdd746e1cb0f765dd2cab329444237bde4946b"
    )
    if rebuild:
        assert native_bytes(SOURCE, "roots\n") == raw
    series = np.frombuffer(raw, "<i4")
    headers = series < 0
    ks = -series[headers]
    cells = series[~headers]
    index = np.cumsum(headers, dtype=np.int32)[~headers] - 1
    assert len(ks) == 72081 and len(cells) == 368266
    assert index.min() >= 0 and cells.max() < WIDTH * len(ROWS)
    assert np.all(np.diff(ks) > 0) and ks[0] > K0 and ks[-1] <= KH
    assert np.all((ks <= K) | (ks % 3 == 0))
    assert np.all((cells % WIDTH + FIRST) % 257 != 0)
    assert len(np.unique(index.astype(np.int64) * WIDTH * len(ROWS) + cells)) == len(
        cells
    )
    full = old_grid()
    full[cells] = 0
    assert (
        digest(full)
        == "cb3135821a08cdb247da6cea8a1dd46f910dddef1c2f389b46af4e48ced96a10"
    )
    if rebuild:
        direct = np.ones((len(ROWS), WIDTH), np.uint8)
        direct[:, np.arange(FIRST, END) % 257 == 0] = 0
        assert int(direct.sum()) == INITIAL
        direct.flat[cells] = 0
        assert (
            native(SOURCE, "cubic\n")
            == np.packbits(direct, bitorder="little").tobytes()
        )
    return ks, cells, index, full


def independent(ks, cells, index):
    # A separate enumeration by primality testing and two power characters.
    checked = []
    eligible = 0
    for k in range(K0 + 1, KH + 1):
        if k > K and k % 3:
            continue
        p = M * k + 1
        if not fmpz(p).is_prime():
            continue
        eligible += 1
        if powmod(A, (p - 1) // 2, p) != (-1) ** k % p:
            continue
        if (powmod(A, (p - 1) // 3, p) == 1) == (k % 3 == 0):
            checked.append(k)
    assert eligible == 295011 and checked == ks.tolist()
    # Bypass both native matchers. Verify the original polynomial at every hit.
    for k, cell in zip(ks[index].tolist(), cells.tolist(), strict=True):
        row, col = divmod(cell, WIDTH)
        v = ROWS[row] * (col + FIRST)
        p = M * k + 1
        x = pow(A * v**6, D, p)
        assert (x * x - x + 1) % p == 0
    print(
        "Eligible, scheduled, verified incidences", eligible, len(checked), len(cells)
    )


def bench(ks, order):
    plans = (np.arange(5000), order[:5000])
    request = (
        "compare\n" + "\n".join(" ".join(map(str, ks[idx])) for idx in plans) + "\n"
    )
    trace = np.frombuffer(gzip.decompress(LOG.read_bytes()), "<i4")
    breaks = np.flatnonzero(trace < 0)
    ends = np.append(breaks[1:], len(trace))
    expected = [
        np.concatenate([trace[breaks[i] : ends[i]] for i in idx]).tobytes()
        for idx in plans
    ]
    assert native_bytes(SOURCE, request) == b"".join(expected[i] for i in (0, 1, 1, 0))


def score(ks, cells, index, compare):
    h = 1 + (ks % 3 == 0).astype(np.int32)
    costs = 2 * ks // h
    order = np.argsort(costs, kind="stable")
    if compare:
        bench(ks, order)
    assert costs.max() <= 2 * K
    hazards = -np.log1p(-h / ks)
    old = old_grid()
    for count in (5000, 10000, 20000, int(np.sum(ks <= (1 << 41) // M))):
        assert costs[order[count - 1]] <= 2 * K
        for name, chosen in (
            ("increasing", np.arange(count)),
            ("prioritized", order[:count]),
        ):
            active = np.zeros(len(ks), bool)
            active[chosen] = True
            hits = cells[active[index]]
            expected = old.sum() * (-expm1(-hazards[chosen].sum()))
            found = int(old[np.unique(hits)].sum())
            print(
                count,
                name,
                "doubles, expected, found",
                int(h[chosen].sum() - count),
                expected,
                found,
            )
    middle = old.copy()
    middle[cells[ks[index] <= K]] = 0
    assert int(middle.sum()) == 4_509_679
    print(
        "Complete through 42, active, remaining, upper double-root lookups",
        int(np.sum(ks <= K)),
        int(middle.sum()),
        int(np.sum(ks > K)),
    )
    print(
        "Predicted total after prioritized sieve", int(old.sum()) * exp(-hazards.sum())
    )
    return hazards


def extra(grid):
    # Cover both halves of all 64 single-root trials from the contact test.
    old = old_grid()
    covered = set()
    new = []
    for p, _ in test_primes():
        k = (p - 1) // M
        assert k > KH and k % 3
        new.append(k)
        lookup = defaultdict(list)
        for s in range(FIRST, END):
            if s % 257:
                lookup[pow(s, 3 * M, p)].append(s)
        target = -pow(A, -3 * D, p)
        for row, q in enumerate(ROWS):
            for s in lookup.get(target * pow(q, -3 * M, p) % p, ()):
                x = powmod(A * (s * q) ** 6, D, p)
                assert (x * x - x + 1) % p == 0
                cell = WIDTH * row + s - FIRST
                if old[cell]:
                    covered.add((p, s, q))
    contacts = {(p, s, q) for p, pairs in actual_contacts() for s, q in pairs}
    assert len(contacts) == 43 and contacts <= covered
    positions = {q: i for i, q in enumerate(ROWS)}
    mask = np.array([WIDTH * positions[q] + s - FIRST for p, s, q in covered])
    transfers = np.array([WIDTH * positions[q] + s - FIRST for p, s, q in contacts])
    print(
        "After scheduled screen, new contact hits, full extra band",
        int(grid[transfers].sum()),
        int(grid[np.unique(mask)].sum()),
    )
    assert len(new) == 64
    assert int(grid[transfers].sum()) == 41 and int(grid[np.unique(mask)].sum()) == 56
    grid[mask] = 0
    assert int(grid.sum()) == 4_474_138
    assert (
        digest(grid)
        == "82ff8e4bdd7670b6b91be02936b8f633265b9e0496edb508070c02ca3d9f8225"
    )
    print(
        "Final survivor count, composite count and hash",
        int(grid.sum()),
        INITIAL - int(grid.sum()),
        digest(grid),
    )
    return fsum(-log1p(-1 / k) for k in new)


def forecast(grid, scale, medians):
    values = (
        np.array(ROWS, np.int32)[:, None] * np.arange(FIRST, END, dtype=np.int32)
    ).reshape(-1)[grid.view(bool)]
    values.sort()
    for weight, median in zip((1.0, 0.8), medians, strict=True):
        total = 0.0
        count = None
        for j in range(0, len(values), 32768):
            log_sizes = 2 * D * (log(A) + 6 * np.log(values[j : j + 32768]))
            costs = -np.log1p(-weight * scale / log_sizes)
            if count is None and total + costs.sum() >= log(2):
                part = total + np.cumsum(costs)
                pos = int(part.searchsorted(log(2)))
                assert (
                    pos > 0
                    and part[pos - 1] < log(2) - 1e-11
                    and part[pos] > log(2) + 1e-11
                )
                count = j + pos + 1
                print("Bracket", part[pos - 1], part[pos])
            total += costs.sum()
        assert count == median
        print(
            "Rate weight, tests, max v, seconds per test, chance",
            weight,
            count,
            values[count - 1],
            31557600 / count,
            -expm1(-total),
        )


def verify_threshold(ks, grid):
    # Independently accumulate the exact local fractions with outward rounding.
    ctx.prec = 160
    factor = arb(1)
    for k in ks.tolist():
        h = 2 if k % 3 == 0 else 1
        factor *= arb(k) / (k - h)
    for p, _ in test_primes():
        k = (p - 1) // M
        factor *= arb(k) / (k - 1)
    print("Interval rate multiplier", factor)
    survival_error(int(grid.sum()), Fraction(228, 10**9), K)
    check_pivot(
        grid.reshape(len(ROWS), WIDTH), 234_955_779, 3_077_621, factor, arb("2.28e-7")
    )


def run(rebuild=False, audit=False, compare=False):
    ks, cells, index, grid = load(rebuild)
    if audit:
        independent(ks, cells, index)
    hazards = score(ks, cells, index, compare)
    bonus = extra(grid)
    assert (
        np.packbits(grid, bitorder="little").tobytes()
        == LOG.with_suffix(".bits").read_bytes()
    )
    verify_threshold(ks, grid)
    factor = exp(hazards.sum() + bonus)
    euler = float(arb.const_euler().exp())
    print("Modeled enrichment", factor, "equivalent bits", 40 * factor)
    forecast(grid, euler * 40 * log(2) * factor, (3077621, 3850666))
    print("Using the 42-bit cutoff as anchor")
    forecast(
        grid,
        euler * 42 * log(2) * exp(hazards[ks > K].sum() + bonus),
        (3077494, 3850506),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    resource.setrlimit(resource.RLIMIT_CPU, (16, 17))
    parser = argparse.ArgumentParser()
    parser.add_argument("--audit", action="store_true")
    parser.add_argument("--rebuild", action="store_true")
    parser.add_argument("--compare", action="store_true")
    args = parser.parse_args()
    started = process_time()
    run(args.rebuild, args.audit, args.compare)
    print("Python CPU seconds", process_time() - started)
