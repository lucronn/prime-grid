"""How much a common catalogue of raw seed sequences can expose on the shift-four grid."""

from collections import Counter
from hashlib import sha256
from itertools import product
from time import process_time

import numpy as np
from flint import arb, ctx

from gfn_shift_four import SIZE, axis, census


POOL = 3_600_000
HUBS = 304
CAMPAIGNS = ((1_562_424, "112535.807783"), (1_578_221, "113653.136004"))
REPORT = (2, 3, 4, 5, 6, 7, 8, 9, 12, 16, 24, 32, 46, 47, 48, 53, 64, 94, 128, 256, 304)


def seed_order(left, right):
    frequency = Counter(p for row in left + right for p in set(row) if p != 2)
    order = sorted(frequency, key=lambda p: (-frequency[p], p))
    assert len(order) == HUBS
    return {p: i+1 for i, p in enumerate(order)}


def thresholds(values, x, y, left, right):
    """Largest and second largest distinct odd-seed ranks in each product."""
    ranks = seed_order(left, right)

    def two(row):
        support = sorted({ranks[p] for p in row if p != 2}, reverse=True)
        return support[0], support[1] if len(support) > 1 else 0

    u, v = np.asarray([two(row) for row in right], dtype=np.uint16).T
    highest = np.full(len(values), HUBS+1, dtype=np.uint16)
    second = highest.copy()
    first_x = highest.copy()
    first_y = highest.copy()
    count = np.zeros(len(values), dtype=np.uint16)
    columns = np.asarray(y, dtype=np.uint64)
    for i, a in enumerate(x):
        products = columns*a
        indices = np.minimum(values.searchsorted(products), len(values)-1)
        j = np.flatnonzero(values[indices] == products)
        k = indices[j]
        e, f = two(left[i])
        # With tied maxima both copies must disappear. Otherwise the runner-up
        # comes from the winning axis or is the other axis's maximum.
        second_rank = np.where(e == u[j], np.maximum(f, v[j]),
                               np.where(e > u[j], np.maximum(f, u[j]), np.maximum(e, v[j])))
        assert np.all((count[k] == 0) | (second[k] == second_rank))
        fresh = count[k] == 0
        first_x[k[fresh]] = i
        first_y[k[fresh]] = j[fresh]
        count[k] += 1
        highest[k] = np.maximum(e, u[j])
        second[k] = second_rank

    assert count.min() > 0 and count.sum() == 3_875_219
    assert np.all((second > 0) & (second < highest))
    for i in range(0, len(values), 14217):
        direct = [rank for p, rank in ranks.items() if int(values[i]) % p == 0]
        assert (direct[-1], direct[-2]) == (highest[i], second[i])
    for label, array, expected in (
        ("one outsider", second, "2e90f62d1eeb035bfb07fca5f06da524c17a71b2e05eaaf73b2442f727560982"),
        ("all hubs", highest, "3dd8f925c1e42a62229012645ba0a389c766607eea457f0cc606b50bd248e82a"),
    ):
        digest = sha256(array.astype("<u2", copy=False).tobytes()).hexdigest()
        print(label, digest)
        assert digest == expected

    unique = count == 1
    assert unique.sum() == 3_343_618

    def forced_keys(index):
        first = np.full(SIZE, HUBS+1, dtype=np.uint16)
        np.minimum.at(first, index[unique], second[unique])
        return np.bincount(first, minlength=HUBS+2).cumsum()[:HUBS+1]

    stars = np.bincount(second, minlength=HUBS+1).cumsum()
    core = np.bincount(highest, minlength=HUBS+1).cumsum()
    lx, ly = forced_keys(first_x), forced_keys(first_y)
    print("Hubs, covered, zero outsiders, one outsider, forced left and right")
    for h in REPORT:
        print(h, stars[h], core[h], stars[h]-core[h], lx[h], ly[h])
    print("First hubs for 1%, half, all, all axes", stars.searchsorted(POOL//100),
          stars.searchsorted(POOL//2), stars.searchsorted(POOL), (lx+ly).searchsorted(2*SIZE))
    return stars, lx+ly


def best_gain(linear, price):
    """Maximize linear*d - price*(2**d-1) over d>=0 by concavity."""
    log_two = arb(2).log()
    slope = price*log_two
    if linear < slope:
        return arb(0), arb(0)
    assert linear > slope
    depth = (linear/slope).log()/log_two
    return depth, linear*depth-linear/log_two+price


def prices(stars, keys):
    b = 83 + (arb(13)/8).log()/arb(2).log()
    octave = (arb("428.915212")+arb("8.912963"))*13/3
    assert b+18 < 102
    for quota, years in CAMPAIGNS:
        budget = arb(years)
        p = 1-(-arb(2).log()/quota).exp()
        assert 0 < p < arb("1e-6")
        assert octave*(2**18-1)/SIZE > budget
        linear = budget/(b-arb(".000102"))
        trials = {}
        for h in range(2, HUBS+1):
            coefficient = linear*min(quota, int(stars[h]))/quota
            cost = octave*int(keys[h])/(2*SIZE)
            assert coefficient < cost  # A full extra octave loses even at the best h.
            depth, gain = best_gain(coefficient, cost)
            if h == 32:
                print("32 hubs, one-octave maximum gross and price", coefficient.str(13), cost.str(13))
            trials[h] = depth, gain
        winner = max(trials, key=lambda h: trials[h][1])
        best_depth, best = trials[winner]
        assert winner == 47 and best < 18
        assert all(gain < best for h, (_, gain) in trials.items() if h != winner)
        depth, gain = best_gain(linear, octave*arb(quota).sqrt()/SIZE)
        assert 0 < depth < 1 and gain*200 < budget
        print("Quota, frozen winner, depth, upper years, percent", quota, winner,
              best_depth.str(14), best.str(14), (100*best/budget).str(12))
        print("Adaptive depth, upper years, percent, speedup", depth.str(14), gain.str(14),
              (100*gain/budget).str(12), (budget/(budget-gain)).str(12))


def controls():
    """Actual small screens with repeated exponents and both possible replies."""
    outcomes = Counter()
    for p, a, c, e in product((11, 13, 19, 23, 29, 31, 37), (1, 2), (1, 2), (1, 2)):
        base = 16*5**a*7**c*p**e
        moduli = (17, 41, 73, 89, 97)
        bit = True
        for q in moduli:
            # The outsider knows all hub residues and the public power of two.
            hub = pow(16, 4, q)*pow(5, 4*a, q)*pow(7, 4*c, q)
            bit &= (hub*pow(p, 4*e, q)+1) % q != 0
        assert bit == all((base**4+1) % q for q in moduli)
        outcomes[bit] += 1
    assert outcomes[True] and outcomes[False]
    print("Small star screen, rejected and retained", outcomes[False], outcomes[True])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable the arithmetic checks")
    ctx.prec = 192
    controls()
    x, left = axis(237377, 247389)
    y, right = axis(219468, 228725)
    live = census(x, y)[:POOL]
    assert len(live) == POOL and live[-1] == 56_032_534_376
    start = process_time()
    stars, keys = thresholds(live, x, y, left, right)
    print("Coverage and checks CPU seconds", process_time()-start)
    prices(stars, keys)
