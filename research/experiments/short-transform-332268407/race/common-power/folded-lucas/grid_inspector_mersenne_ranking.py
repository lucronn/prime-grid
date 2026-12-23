"""Predict each verified historical winner from smaller exponents only."""

from itertools import product
from math import fsum, isqrt
from time import process_time

import numpy as np
from flint import fmpz

from grid_inspector_mersenne_gaps import DENSITY
from grid_select_conditional import band, known, prime_table

SMALL = (4, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31)
PERIODS = (24, 30, 210, 2310, 32766, 32767, 32768)
DIGITS = (1, 4, 7, 10, 13, 16)
POWERS = (1, -1, 2, -2)


def peers(low, width):
    flags = np.ones(width, dtype=bool)
    for q in prime_table(isqrt(low + width)):
        assert q < low
        flags[-low % q :: q] = False
    p = low + np.flatnonzero(flags)
    assert all(fmpz(int(x)).is_prime() for x in p[::149])
    rate = DENSITY * np.log(np.where(p % 4 == 1, 6, 2) * p) / p
    odds = rate / (1 - rate)
    return p, odds / odds.sum()


def features(p):
    for q in SMALL:
        yield "small", q, p % q
    for q in PERIODS:
        yield "period", q, p % q
    for j in DIGITS:
        yield "bits", j, (p >> j) & 7


def predict(p, weights, history):
    small = np.ones(len(p))
    bits = np.ones(len(p))
    period = np.zeros(len(p))
    for name, j, r in features(p):
        observed, expected = history[name, j]
        ratios = (observed + 0.5) / (expected + 0.5)
        if name == "small":
            small *= ratios[r]
        elif name == "period":
            period += ratios[r]
        else:
            bits *= ratios[r]
    experts = [np.ones(len(p))]
    for score in (small, period / len(PERIODS), bits):
        for power in POWERS:
            change = score**power
            experts.append(change / (weights @ change))
    coordinates = np.column_stack((small, period / len(PERIODS), bits))
    return np.array(experts), np.log(coordinates)


def update(p, weights, row, history):
    for name, j, r in features(p):
        size = 8 if name == "bits" else j
        if (name, j) not in history:
            history[name, j] = np.zeros((2, size))
        observed, expected = history[name, j]
        observed[r[row]] += 1
        expected += np.bincount(r, weights=weights, minlength=size)


def score_floor(weights, logs, row):
    """Cover every gradient direction by boxes on the faces of a cube."""
    scaled = (logs - logs[row]) / logs.std(axis=0)
    # Round the normalized differences to fixed point for integer box bounds.
    differences = scaled[weights > weights[row] * (1 + 1e-10)]
    assert np.abs(differences).max() < 2**20
    better = np.rint(differences * 2**24).astype(np.int64)
    enough = 175
    minimum = len(better)
    assert minimum >= enough
    for j in range(3):
        other = np.delete(better, j, axis=1)
        magnitude = np.abs(other).sum(axis=1)
        for sign in (-1, 1):
            lead = sign * better[:, j]
            # The tuple (a,b,d) represents a square centered at (a/d,b/d)
            # with half-width 1/d on this face of the unit cube.
            stack = [(0, 0, 1)]
            while stack:
                a, b, d = stack.pop()
                lower = d * lead + other @ (a, b) - magnitude
                # Each dot product loses at most 1.5*d from rounding.
                count = int(np.count_nonzero(lower > 16 * d))
                if count >= enough:
                    minimum = min(minimum, count)
                    continue
                assert d < 4096
                for da, db in product((-1, 1), repeat=2):
                    stack.append((2 * a + da, 2 * b + db, 2 * d))
    return minimum


def main():
    start = process_time()
    test, train = known()
    cases = train + test
    assert len({band(x) for x in cases}) == len(cases) and sorted(cases) == cases
    history = {}
    relative = np.ones(1 + 3 * len(POWERS))
    evidence = 1.0
    ranks = []
    sizes = []
    first14 = []
    best_ranks = []
    floors = []
    print(
        "Exponent, population, prior rank, mixture rank, best single expert, likelihood ratio, guaranteed better peers"
    )
    for winner in cases:
        low, width = band(winner)
        p, weights = peers(low, width)
        row = int(p.searchsorted(winner))
        assert p[row] == winner
        if winner in test:
            multipliers, logs = predict(p, weights, history)
            assert np.max(abs(multipliers @ weights - 1)) < 1e-12
            scores = (relative / relative.sum()) @ multipliers
            proposal = weights * scores
            assert abs(fsum(proposal) - 1) < 1e-12
            order = np.argsort(-proposal, kind="stable")
            prior = 1 + np.count_nonzero(weights > weights[row])
            rank = 1 + int(np.flatnonzero(order == row)[0])
            individual = weights * multipliers
            best = int((individual > individual[:, row, None]).sum(axis=1).min()) + 1
            floor = score_floor(weights, logs, row)
            assert floor < min(prior, rank, best)
            floors.append(floor)
            print(winner, len(p), prior, rank, best, round(scores[row], 6), floor)
            first14.append(weights[order[:14]].sum())
            sizes.append(len(p))
            ranks.append(rank)
            best_ranks.append(best)
            evidence *= scores[row]
            relative *= multipliers[:, row]
        update(p, weights, row, history)
    assert abs(evidence - relative.mean()) < 1e-12
    assert min(floors) >= 175 and min(ranks) == 2128 and sum(sizes) == 690605
    print(
        "Sizes, hits, expected under reference on realized histories, best, mean percentile, decile count",
        sum(sizes),
        sum(r <= 14 for r in ranks),
        fsum(first14),
        min(ranks),
        np.mean(np.array(ranks) / sizes),
        sum(10 * r <= n for r, n in zip(ranks, sizes)),
    )
    print(
        "Best optimistic expert rank, individual likelihood ratios, mixture",
        min(best_ranks),
        relative,
        evidence,
    )
    print("CPU", process_time() - start)


if __name__ == "__main__":
    main()
