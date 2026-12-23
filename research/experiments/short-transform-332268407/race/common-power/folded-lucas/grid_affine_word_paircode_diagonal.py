"""Check the viewer's fixed 150-diagonal bands against a fresh trial interval.

Compare the destination with all old survivors at the next cutoff, 2**37.
Report the source and the split by divisibility of N-1 by 43 as controls.
This measures further sieve survival. Every survivor is still unlabeled.
"""
from bisect import bisect_right
from hashlib import sha256
from math import comb, exp, isqrt
from time import process_time

import numpy as np
from flint import ctx, fmpz

from grid_affine_word_paircode import (
    BITS, D, K, P, SEED, RATE, YEAR, divisors, make_pairs, multiplier, price, production,
)
from grid_affine_word_twist_density import progression
from grid_diagonal_holdout import STEP, WINNER, signed_offsets
from grid_strip_holdout import small_primes


OLD_LIMIT = 70_351_323_137
NEW_BITS = 37


def screen(pairs):
    trial = list(small_primes(isqrt(1 << NEW_BITS)))
    primes = progression(2*D, 1, NEW_BITS, trial)
    assert primes == [q for q in range(2*D+1, 1 << NEW_BITS, 2*D) if fmpz(q).is_prime()]
    old = bisect_right(primes, OLD_LIMIT)
    assert old == 22_413 and primes[old-1] == OLD_LIMIT
    first = divisors(pairs, primes)
    before = bisect_right(primes, 1 << 36)
    mask = (first == 0) | (first > before)
    assert sha256(mask).hexdigest() == "d10a4741312f5dac970cb6a3d87303895e9b7c5d9e371b93db0012e5e2a415af"
    print("Eligible primes, additional primes, final limit", len(primes), len(primes)-old, primes[-1])
    digest = sha256(first == 0).hexdigest()
    assert digest == "cbfb0f08c9a22d6113683d7c354611e0019ad0139cc2f34997342a4673bd5bf7"
    print("Final survival digest", digest)
    return first, old


def occupancy(pairs, first, old):
    # Rows of the array index the upper 12 choices, columns the lower 12.
    half = BITS // 2
    side = 1 << half
    low = np.array([pow(multiplier(pairs[:half], i) << K, D, STEP) for i in range(side)])
    high = np.array([pow(multiplier(pairs[half:], i), D, STEP) for i in range(side)])
    counts = np.zeros((3, STEP), dtype=np.int64)
    rows = first.reshape(side, side)
    for top, strikes in zip(high, rows, strict=True):
        residues = top * low % STEP
        live = strikes == 0
        counts[0] += np.bincount(residues, minlength=STEP)
        counts[1] += np.bincount(residues[live | (strikes > old)], minlength=STEP)
        counts[2] += np.bincount(residues[live], minlength=STEP)
    assert tuple(counts.sum(axis=1)) == (1 << BITS, 8_301_352, 8_084_505)
    assert counts[0, ::43].sum() == 3 * (1 << (BITS-2))
    return counts


def report(counts, lengths):
    offsets = np.arange(STEP)
    multiple = offsets % 43 == 0
    print("Group, occupied residues, raw, old, final, additional removals, retention percent")
    groups = {}
    for name, shift in (("all", None), ("source", 0), ("destination", WINNER)):
        selected = counts[0] > 0
        if shift is not None:
            band = [s*(z+shift) % STEP for z in signed_offsets() for s in (-1, 1)]
            selected &= np.isin(offsets, band)
        groups[name] = int(counts[2, selected].sum())
        for group, mask in (("total", selected), ("43", selected & multiple),
                            ("other", selected & ~multiple)):
            raw, old, final = counts[:, mask].sum(axis=1)
            print(name, group, mask.sum(), raw, old, final, old-final, f"{100*final/old:.6f}")
    occupied = counts[2, counts[2] > 0]
    smallest = int(occupied.min())
    destination = groups["destination"]
    print("Final min and max per occupied residue", smallest, occupied.max())
    assert (smallest, destination) == (1433, 210_402)
    total = int(occupied.sum())
    price(total, lengths, NEW_BITS)

    # Only the direct product with the original common exponent is priced here.
    width, _, exponent_width = (row[0] for row in lengths)
    writes = (width-1)*(exponent_width-2)
    draws = int(8*RATE*YEAR / writes)
    mean = total*exp(np.euler_gamma)*NEW_BITS/width
    assert draws == 513 and mean <= 1.603735
    print("Destination bound under modeled mean", draws*mean/destination)

    # For integer hit counts the line through f(1), f(2) bounds concave f above.
    def hit_chance(hits):
        return 1 - comb(smallest-hits, draws)/comb(smallest, draws)

    slope = hit_chance(2)-hit_chance(1)
    print("Best residue-only bound under modeled mean", hit_chance(1)+(mean-1)*slope)
    print("Mean where the bound crosses half", 1+(.5-hit_chance(1))/slope)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.threads = 1
    ctx.prec = 192
    start = process_time()
    choices = make_pairs(P, SEED, BITS, 1 << 45, 1 << 41)
    report(occupancy(choices, *screen(choices)), production(choices))
    print("CPU seconds excluding compiler", process_time()-start)
