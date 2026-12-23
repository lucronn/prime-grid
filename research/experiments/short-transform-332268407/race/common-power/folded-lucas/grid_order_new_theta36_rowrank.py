"""Check the observation set of local overlap rankings and bound their prize-size yield."""
from math import gcd, prod
from random import Random

import numpy as np
from flint import arb, ctx

from grid_order_new_theta36_rowlearn import RADIUS, geometry
from grid_order_new_theta36_rowmask import (
    GUESSES, ROWS, START_BITS, WIDTH, check_constants, nomination_factor,
    rectangle_cost, verify_theta,
)


def ranking_bound(parts, radius, percent, minimum_guesses):
    """Use the same tile geometry for every slot group, padding short edge tiles."""
    bits, limit, margin, reserve = 50, 8_000_000, 300_000, 3_000_000
    assert ROWS % parts == 0
    rows = ROWS // parts
    columns = (WIDTH + parts - 1) // parts
    rectangles = [(rows, WIDTH), (ROWS-rows, columns)]
    rectangles.extend([(rows, columns+2*radius)] * (2*radius))
    area = sum(height*width for height, width in rectangles)
    cost, deviation = rectangle_cost(bits, rectangles, limit)
    factor, _ = nomination_factor(bits, margin)

    # The true transcript tail is charged once per tile. The ideal-residue
    # experiment weights the variable level of each remaining transcript.
    room = START_BITS - 130 - cost - 2*margin
    assert room > reserve > 2*bits
    tail = parts**2 * (deviation/(room-reserve))**2
    reciprocal = 2/room * (1 + deviation/room + deviation**2/(room*reserve))
    per_guess = parts**2 * factor * reciprocal
    upper = tail + GUESSES*per_guess
    assert 100*upper < arb(percent)
    assert tail + (minimum_guesses-1)*per_guess < arb(1)/2
    assert tail + minimum_guesses*per_guess > arb(1)/2
    print("Tiles, rows, columns, area, cost, deviation, room",
          parts**2, rows, columns, area, cost.str(15), deviation.str(15), room.str(15))
    print("Tail total, per guess, percent upper, necessary guesses",
          tail.str(15), per_guess.str(15), (100*upper).str(15), minimum_guesses)


def top_keys(scores, slope, cap):
    """Keep the best occurrence per numerical label, including short slopes."""
    best = {}
    for (t, i), value in scores.items():
        key = t*slope + i
        best[key] = max(best.get(key, value), value)
    return set(sorted(best, key=best.get, reverse=True)[:cap])


def tile_control():
    """Rebuild frozen features using only the three reported regions in each tile."""
    rng = Random(178_315)
    width, domain = 31, 29
    radius = RADIUS
    wheel = prod((2, 3, 5, 7, 11, 13))
    checked = comparisons = duplicates = 0
    for trial in range(32):
        slope = (1, 7, 31, 59)[trial % 4]
        start = rng.randrange(100_000, 200_000)
        draws = [0, domain-1, 1, 1] + [rng.randrange(domain) for _ in range(12)]
        rng.shuffle(draws)
        times = sorted(set(draws))
        indices = np.asarray(times)[:, None] + np.arange(-radius, radius+1)
        labels = 1 + 17*(start + slope*indices[:, :, None] + np.arange(width))
        masks = np.gcd(labels, wheel) == 1
        masks[(indices < 0) | (indices >= domain)] = False
        # Make priorities address-specific and force score ties on some trials.
        weights = np.array([rng.randrange(-2, 3) for _ in range(45)])
        if trial % 3 == 0:
            weights.fill(0)
        priorities = {(t, i): rng.random() for t in times for i in range(width)}

        def features(visible):
            rows, cols = np.nonzero(visible[:, radius, :])
            values = geometry(visible)
            return {(times[r], int(i)): tuple(v)
                    for r, i, v in zip(rows, cols, values, strict=True)}

        def scores(cells):
            return {key: (np.dot(value, weights), priorities[key], key)
                    for key, value in cells.items()}

        baseline = features(masks)
        full = scores(baseline)
        duplicates += len(full) - len(top_keys(full, slope, len(full)))
        for t, i in full:
            assert gcd(1+17*(start+t*slope+i), wheel) == 1
        caps = (1, 7, 17)
        pooled = {cap: set() for cap in caps}
        for first in range(0, len(draws), 4):
            slots = set(draws[first:first+4])
            picked = [j for j, t in enumerate(times) if t in slots]
            for left in range(0, width, 8):
                right = min(left+8, width)
                visible = np.zeros_like(masks)
                visible[picked, radius, :] = masks[picked, radius, :]
                visible[:, radius, left:right] = masks[:, radius, left:right]
                halo = slice(max(0, left-radius), right+radius)
                visible[picked, :, halo] = masks[picked, :, halo]
                tile = {key: value for key, value in features(visible).items()
                        if key[0] in slots and left <= key[1] < right}
                assert tile == {key: value for key, value in baseline.items()
                                if key[0] in slots and left <= key[1] < right}
                checked += len(tile)
                local = scores(tile)
                for cap in caps:
                    pooled[cap].update(top_keys(local, slope, cap))
        for cap in caps:
            assert top_keys(full, slope, cap) <= pooled[cap]
            comparisons += 1
    assert duplicates > 0
    print("Feature vectors, top-k comparisons, repeated survivor labels",
          checked, comparisons, duplicates)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    ctx.prec = 1100
    check_constants()
    ctx.prec = 192
    verify_theta()
    ranking_bound(8, RADIUS, "9.086", 4302)
    ranking_bound(4, 0, "2.776", 13553)
    tile_control()
