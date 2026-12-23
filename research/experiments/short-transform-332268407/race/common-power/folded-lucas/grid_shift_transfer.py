"""Check the two scanner shifts on the historical record and the untested exponent pool."""

from math import expm1, fsum, isqrt
from time import perf_counter

import numpy as np
from flint import ctx

from grid_census import CURRENT, LIMIT, MINIMUM, PLAN, STEPS, YEAR, checked_ms, range_data
from grid_companion_powers import LAST, WIDTH
from grid_exponent_curves import grid_primes, listed
from grid_select_conditional import LATER, known, matched, prime_table

LEFT = 2310
UP = 330 * WIDTH


def scores(groups, direction):
    points = np.concatenate([ps for _, ps in groups])
    shifted = np.unique(np.concatenate((points + direction*LEFT, points + direction*UP)))
    # grid_primes checks both screen coordinates and independently verifies each pixel.
    primes = grid_primes(shifted.tolist())
    print("Groups, eligible exponents, distinct neighbor values", len(groups), len(points), len(shifted))
    distributions = []
    for winner, ps in groups:
        weights = np.log(40 * ps) / ps
        horizontal = np.isin(ps + direction*LEFT, primes)
        vertical = np.isin(ps + direction*UP, primes)
        score = horizontal.astype(int) + vertical
        probs = np.bincount(score, weights=weights, minlength=3) / weights.sum()
        i = int(ps.searchsorted(winner))
        distributions.append((int(score[i]), probs))
        print("Record, eligible, horizontal, vertical, score mean", winner, len(ps),
              int(horizontal[i]), int(vertical[i]), round(probs[1] + 2 * probs[2], 6))
    return distributions


def compare(name, subset):
    total = both = 0
    dist = pair_dist = np.array([1.0])
    for score, probs in subset:
        total += score
        both += score == 2
        dist = np.convolve(dist, probs)
        pair_dist = np.convolve(pair_dist, [1 - probs[2], probs[2]])
    for label, hits, mass in (("overlaps", total, dist), ("both", both, pair_dist)):
        assert abs(mass.sum() - 1) < 1e-12
        print(name, label, "observed, expected, inclusive upper tail",
              hits, np.arange(len(mass)) @ mass, mass[hits:].sum())


def historical():
    recent, older = known()
    groups = []
    mirrored = []
    for winner in older + recent + list(LATER):
        _, ps = matched(winner, 24)
        ps = ps[(LAST - ps) % WIDTH >= LEFT]
        assert winner in ps and ps[-1] + UP <= LAST
        groups.append((winner, ps))
        # Reverse the displacement inside one half. Restrict both directions to
        # the exact same controls, with no clipping or crossing through the origin.
        if winner in recent and (LAST - winner) % WIDTH < WIDTH - LEFT:
            interior = ps[(LAST - ps) % WIDTH < WIDTH - LEFT]
            assert winner in interior and interior[0] > UP
            mirrored.append((winner, interior))

    original = scores(groups[:-len(LATER)], 1)
    compare("older", original[:len(older)])
    compare("recent", original[len(older):])
    compare("all", original)
    compare("two larger records", scores(groups[-len(LATER):], 1))
    compare("interior forward", scores(mirrored, 1))
    compare("interior reverse", scores(mirrored, -1))


def overlap_flags(ps):
    # Independently sieve just the odd pixel values spanned by the four moves.
    low, high = int(ps[0]) - UP, int(ps[-1]) + UP
    assert low % 2 == high % 2 == 1 and low > isqrt(high) and high <= LAST
    flags = np.ones(1 + (high - low)//2, dtype=bool)
    for q in prime_table(isqrt(high)):
        if q > 2:
            flags[(-low * pow(2, -1, q)) % q::q] = False
    assert flags[(ps-low)//2].all()

    moves = (LEFT, UP, -LEFT, -UP)
    x = (LAST - ps) % WIDTH
    pattern = np.zeros(len(ps), dtype=np.uint8)
    for bit, d in enumerate(moves):
        hit = flags[(ps + d - low)//2]
        if d == LEFT:
            hit &= x >= LEFT
        if d == -LEFT:
            hit &= x < WIDTH-LEFT
        pattern |= hit.astype(np.uint8) << bit
    sample = np.union1d(ps[::997], ps[pattern == 15])
    pixels = np.unique(np.concatenate([sample + d for d in (0, *moves)]))
    assert pixels[flags[(pixels-low)//2]].tolist() == grid_primes(pixels.tolist())
    print("Independent viewer checks on the prize range", len(pixels))
    return pattern, x


def prize():
    ps, levels, _, pm = range_data()
    assert len(ps) == 2_328_349 and MINIMUM <= ps[0] < ps[-1] < LIMIT
    pattern, x = overlap_flags(ps)
    # Optional additional information: distinguish the two clipped edges from misses.
    edge = (x < LEFT).astype(np.uint8) + 2 * (x >= WIDTH-LEFT).astype(np.uint8)
    seconds = checked_ms()["checked_ms"] / 1000
    trials = int((YEAR / seconds + STEPS) / MINIMUM)
    assert trials == 14
    print("Four-bit counts (left, up, right, down from low to high bit)",
          np.bincount(pattern).tolist())
    for name, classes in (("Left and up", pattern & 3), ("Four moves", pattern),
                          ("Four moves plus clipping", pattern + 16 * edge)):
        values, counts = np.unique(classes, return_counts=True)
        i = int(counts.argmin())
        print(name, "classes, rarest, size, fraction sampled with 14 guesses",
              len(values), int(values[i]), int(counts[i]), trials / counts[i])

    cross = ps[pattern == 15].tolist()
    rates = listed(cross, ps, levels, pm)
    assert len(rates) == len(cross) == 7181
    first = cross[0]
    y0, x0 = divmod(LAST-first, WIDTH)
    print("First cross, x, y, four neighbors", first, x0, y0,
          [first+d for d in (LEFT, UP, -LEFT, -UP)])
    full_steps = sum(cross) - (STEPS if CURRENT in cross else 0)
    print("Crosses in measured plan, full-set years, modeled discovery odds",
          sum(p <= PLAN for p in cross), full_steps*seconds/YEAR,
          -expm1(-fsum(h for _, h in rates)))
    best = sorted(rates, key=lambda row: row[1], reverse=True)[:trials]
    steps = sum(p - (STEPS if p == CURRENT else 0) for p, _ in best)
    assert steps*seconds < YEAR and all(p <= PLAN for p, _ in best)
    print("Days and modeled probability for best 14 by odds",
          steps*seconds/86400, -expm1(-fsum(h for _, h in best)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    started = perf_counter()
    historical()
    prize()
    print("Elapsed seconds", round(perf_counter() - started, 3))
