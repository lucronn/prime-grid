"""Conditional stock for the 200-small-prime subset of the frozen square grid.

Protocol fixed before drawing. Start with the authenticated public 40-bit
mask, preserving original row ownership. Among d-primes absent from every
row multiplier, sort by (live cells on affected columns, prime) and discard
the first 105 supports simultaneously. No rescoring of overlaps.

Run 2^20 proposals for each of seeds 20261223701 and 20261223702. Draw t in
44 dyadic bands from 2^17 to 2^61 and retain with probability 2^band / t.
Use rejection on the original rectangle, then an independent rank draw.
Use only the full 84-bit endpoint, 27-unit Chernoff crossings, the smaller
of the two mean floors, and the existing 40-bit covariance allowance.
Report the implied expected shortage through 1,625,000 jobs. An allocation
of ten jobs is adequate only if the upper bound at that quota is <= 10.
Require the total error for these two and the twelve previous comparisons
to fit the inherited 1e-10 debit. All bounds are conditional on the same
higher-coordinate and terminal-yield model as gfn_family_square_stock.py.
"""

from argparse import ArgumentParser
from bisect import bisect_right
from collections import Counter
from decimal import localcontext
from hashlib import sha256
from itertools import accumulate
from math import ceil, gcd, prod
from pathlib import Path
from random import Random
from struct import pack

import numpy as np
from flint import arb, ctx, fmpz
from gmpy2 import is_prime, jacobi, powmod

from gfn_family_square_census import MASKS, count_live, geometry
from gfn_family_square_check import GEOMETRY
from gfn_family_square_screen import N, STEP, parts
from gfn_family_square_stock import DRAWS, count_bound, ranks, variance_rate
from gfn_family_square_supply import decomposition
from structure import primes_through

SEEDS = (20261223701, 20261223702)
SELECTION = "acf6dbf5a84a4ae113257975c92094d28d80575e52694a941e4da687c54bfbbb"
SAMPLES = (
    (17_363, "f1a44d5171fc27d77bc52b8829257b98369f7337d1c9dd87e2b1b726ce49b293"),
    (17_710, "b46fc21f04181802e83ff0f04bbd963f3e7c2d8e0ce2238a48fcf0df95f32250"),
)
QUOTAS = (1_564_574, 1_582_314, 1_600_000, 1_625_000)
FIRST = 17
BANDS = 44


def subset(path):
    """Keep original column indices throughout, including in both sample hashes."""
    rows, columns = geometry()
    assert (len(rows), len(columns)) == (2675, 3000)
    digest = sha256()
    for y in columns:
        digest.update(pack("<Q", y))
    for row in rows:
        digest.update(pack("<III", row.p, row.q, row.m))
        for mask in (row.raw, row.unique):
            digest.update(mask.to_bytes(375, "little"))
    assert digest.hexdigest() == GEOMETRY

    payload = path.read_bytes()
    assert len(payload) == 375*len(rows) and sha256(payload).hexdigest() == MASKS[40]
    live = [int.from_bytes(payload[i:i+375], "little") for i in range(0, len(payload), 375)]
    assert sum(map(int.bit_count, live)) == 4_179_360
    assert all(not mask & ~r.unique for r, mask in zip(rows, live, strict=True))
    matrix = np.frombuffer(payload, np.uint8).reshape(len(rows), 375)
    weights = np.unpackbits(matrix, axis=1, bitorder="little").sum(axis=0).tolist()

    factors = [{int(p) for p, _ in fmpz(decomposition(y)[1]).factor()} for y in columns]
    primes = set.union(*factors)
    protected = {int(p) for m in {r.m for r in rows} for p, _ in fmpz(m).factor()}
    assert protected <= primes and len(primes) == 305
    costs = Counter()
    for weight, support in zip(weights, factors, strict=True):
        for p in support:
            costs[p] += weight
    ranking = sorted((costs[p], p) for p in primes-protected)
    dropped = {p for _, p in ranking[:105]}
    keep = [j for j, support in enumerate(factors) if dropped.isdisjoint(support)]

    # Independently score each prime by intersecting its support with the
    # packed row masks. The multiplier test and final selection use gcd.
    row_product = prod({r.m for r in rows})
    check = []
    for p in primes_through(2017):
        if row_product % p == 0:
            continue
        affected = sum(1 << j for j, y in enumerate(columns) if y % p == 0)
        if affected:
            check.append((sum((m & affected).bit_count() for m in live), p))
    assert sorted(check) == ranking
    product = prod(dropped)
    assert keep == [j for j, y in enumerate(columns) if gcd(product, y) == 1]
    used = set.union(*(factors[j] for j in keep))
    assert used == primes-dropped and len(used) == 200

    kept = sum(1 << j for j in keep)
    reduced = [m & kept for m in live]
    population = sum(map(int.bit_count, reduced))
    assert population == sum(weights[j] for j in keep)
    digest = sha256(pack(f"<{len(keep)}H", *keep)).hexdigest()
    assert len(keep) == 2654 and digest == SELECTION
    counts = count_live(rows, columns, reduced)
    assert counts == (1_779_530, 1_905_091, 3_684_621)
    print("Kept columns, small primes, digest of original uint16 indices", len(keep), len(used), digest)
    print("Last dropped and first kept (live cost, prime)", ranking[104:106])
    print("Raw, unique", sum((r.raw & kept).bit_count() for r in rows),
          sum((r.unique & kept).bit_count() for r in rows))
    print("40-bit square, twice-square, total", *counts)
    print("Deleted, sum of dropped supports", 4_179_360-population, sum(costs[p] for p in dropped))
    return rows, columns, reduced


def sample(rows, columns, live, *, by_rank):
    """One full endpoint per sample, with an independent sign check on every pass."""
    seed = SEEDS[by_rank]
    rng = Random(seed)
    prefix = list(accumulate(map(int.bit_count, live), initial=0))
    digest = sha256()
    stats = Counter()
    assert DRAWS == ranks.DRAWS == 1 << 20
    assert STEP == 4*N and STEP << FIRST == 1 << 40
    assert FIRST+BANDS == ranks.LAST+1 and STEP << (FIRST+BANDS) == 1 << 84
    for _ in range(DRAWS):
        band = rng.randrange(FIRST, FIRST+BANDS)
        low = 1 << band
        t = low + rng.getrandbits(band) if by_rank else rng.randrange(low, 2*low)
        if rng.randrange(t) >= low:
            continue
        stats["retained"] += 1
        q = 1+STEP*t
        if not is_prime(q):
            continue
        stats["probable"] += 1
        if stats["probable"] <= 64:
            assert fmpz(q).is_prime()
        if by_rank:
            rank = rng.randrange(prefix[-1])
            i = bisect_right(prefix, rank)-1
            j = ranks.select(live[i], rank-prefix[i])
        else:
            while True:
                i, j = divmod(rng.randrange(len(rows)*len(columns)), len(columns))
                if (live[i] >> j) & 1:
                    break
        radix = rows[i].key*columns[j]
        s, root = parts(radix)
        sign = int(jacobi(root, q))
        quartic = int(powmod(2, N*t, q))
        direct = int(powmod(radix, (q-1)//4, q))
        assert quartic in (1, q-1) and direct in (1, q-1)
        assert direct == sign*pow(quartic, s, q) % q
        target = -1 if t % 2 else 1
        match = direct == target % q
        stats["hits"] += match
        if match != (sign == target):
            assert s % 2 and quartic == q-1
            stats["missed" if match else "spurious"] += 1
        digest.update(pack("<QI?", t, i*len(columns)+j, match))
    assert stats["missed"] and stats["spurious"]
    assert (stats["hits"], digest.hexdigest()) == SAMPLES[by_rank]
    print("Seed, diagnostics, SHA-256", seed, dict(stats), digest.hexdigest())
    return stats["hits"]


def bound(population, counts):
    risk = 14*(-arb(27)).exp()
    assert risk < arb("1e-10")
    print("Combined sampling debit, fourteen comparisons", risk.str(14))
    start = 1 << FIRST
    floors = []
    for h in counts:
        u = count_bound(h)
        estimate = population*(-arb(BANDS*u*start)/(DRAWS*(start-1))).exp()
        floor = int(estimate.floor().unique_fmpz())
        other_u, _, _, other_floor = ranks.interval(h, population, first=FIRST)
        assert (u, floor) == (other_u, other_floor)
        floors.append(floor)
        print("84-bit compatible, upper count, conditional mean floor", h, u, floor)
    worst = min(floors)
    variance = population*variance_rate(start)
    for quota in QUOTAS:
        if worst <= quota:
            print("Mean floor insufficient for quota", quota)
            continue
        shortage = variance/(4*(worst-quota))
        print("Quota, shortage upper rounded up, integer debit, ten sufficient",
              quota, ceil(shortage*10**6)/10**6, ceil(shortage), shortage <= 10)
    # Each fixed debit works at every quota through the indicated crossing.
    for debit in (3, 5, 10):
        limit = worst-ceil(variance/(4*debit))
        assert 4*debit*(worst-limit-1) < variance <= 4*debit*(worst-limit)
        print("Lower mean floor, shortage debit, largest supported quota", worst, debit, limit)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("mask", type=Path, help="Verified 40-bit survivor mask, 375 bytes per row")
    cli.add_argument("--selection-only", action="store_true")
    args = cli.parse_args()
    rows, columns, live = subset(args.mask)
    if not args.selection_only:
        counts = [sample(rows, columns, live, by_rank=mode) for mode in (False, True)]
        with localcontext() as context, ctx.workprec(192):
            context.prec = 60
            bound(sum(map(int.bit_count, live)), counts)
