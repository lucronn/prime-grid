"""Deterministic inert-prime corners for XORs of mixed row intervals."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import prod
from random import Random

import numpy as np

from prime_cube_compact import LOG_HI
from prime_norm_merge_xor import image
from prime_norm_wheel import progression
from prime_row_origin import crt


PRIMES = (5, 11, 17)
STEPS = (1, 3, 7)
K = 2**14
GAP = K * 24**2


def increments(x, d, power=2, *, retain=False):
    period = prod(PRIMES[:d])**power
    label = 31 + GAP*x
    answer = []
    for step in STEPS[:d]:
        residues = {}
        for z, p in enumerate(PRIMES[:d], 1):
            modulus = p**power
            value = (label % p or 1) if retain else 1
            residues[modulus] = (p*value-label)*pow(z*GAP*step, -1, modulus) % modulus
        answer.append(step*(crt(residues) or period))
    return answer


def subgroups(d):
    for z, p in enumerate(PRIMES[:d], 1):
        for group in combinations(range(d), z):
            yield group, p


def check_crt():
    stats = Counter()
    rng = Random(20261219)
    for d in (1, 2, 3):
        P = prod(PRIMES[:d])**2
        sources = range(P) if d < 3 else [rng.randrange(P) for _ in range(512)]
        shifts = {x: increments(x, d) for x in sources}
        weak = {x: increments(x, d, 1) for x in sources}
        for group, p in subgroups(d):
            seen, actual = Counter(), Counter()
            for x, delta in shifts.items():
                y = x + sum(delta[i] for i in group)
                assert (31 + GAP*y) % (p*p) == p
                seen[y % P] += 1
                actual[y] += 1
                naive = x + sum(weak[x][i] for i in group)
                assert (31 + GAP*naive) % p == 0
                stats["missed square"] += (31 + GAP*naive) % (p*p) == 0
                stats["forced corners"] += 1
            if d < 3:
                assert len(seen) == P//(p*p) and set(seen.values()) == {p*p}
                assert max(actual.values()) <= p*p
                stats["integer collisions"] += sum(n-1 for n in actual.values())
            else:
                # The output residue as a function of the input has unit slope at every other prime.
                for z, r in enumerate(PRIMES[:d], 1):
                    images = {(u + len(group)*(r-u)*pow(z, -1, r*r)) % (r*r)
                              for u in range(r*r)}
                    assert len(images) == (1 if p == r else r*r)
                    stats["local maps"] += 1
    assert stats["missed square"] and stats["integer collisions"]
    print("inert CRT", dict(stats))


def residue_maps():
    checks = 0
    for size in (1, 2, 3):
        for z, p in enumerate(PRIMES, 1):
            images = Counter()
            for label in range(p*p):
                goal = p*(label % p or 1)
                y = (label + size*(goal-label)*pow(z, -1, p*p)) % (p*p)
                images[y] += 1
                checks += 1
            if z == size:
                assert max(images.values()) == 2*p
                assert all(y and y % p == 0 for y in images)
            else:
                assert len(images) == p*p
    print("retained-residue cases", checks)


def high_fiber(*, retain=False):
    Q, P = K, (5*11)**2
    n = 15*Q//16
    limit = n - (1+3)*P
    parity = np.zeros(Q, dtype=bool)
    parity[:n] = np.array(progression(31, GAP, n)) % 2
    indices = np.arange(Q)
    orders = [image(poly, K*indices, K*Q)//K for poly in ((4, 1, 0), (12, 3, 0))]
    assert np.array_equal(orders[0], indices)
    assert np.array_equal(orders[1], 3*indices % Q)
    first = (indices < 720) | ((indices >= 2800) & (indices <= 3500))
    pieces = (first, first ^ parity)
    moves = np.array([increments(x, 2, retain=retain) for x in range(limit)]).T
    corners = [np.arange(limit), np.arange(limit)+moves[0], np.arange(limit)+moves[1],
               np.arange(limit)+moves.sum(axis=0)]
    assert all(np.all((0 <= x) & (x < n)) for x in corners)
    assert all(not parity[x].any() for x in corners[1:])
    for values, p in zip(corners[1:], (5, 5, 11)):
        target = (31 + GAP*values) % (p*p)
        assert np.all((target != 0) & (target % p == 0))
        assert np.bincount(values).max() <= (2*p if retain else p*p)
    assert np.array_equal(np.logical_xor.reduce([parity[x] for x in corners]), parity[:limit])
    total_intervals, total_changes = 0, 0
    mixed = np.zeros(limit, dtype=bool)
    for i, (piece, order) in enumerate(zip(pieces, orders)):
        membership = piece[order]
        switches = membership ^ np.roll(membership, 1)
        endpoints = int(switches.sum())
        total_intervals += endpoints//2
        cumulative = np.cumsum(np.tile(switches, 2))
        inv = np.argsort(order)
        for other in (corners[0], corners[2-i]):
            preimages = np.bincount(other, minlength=Q)
            multiplicity = int(preimages.max())
            assert multiplicity <= (10 if retain else 25)
            start = inv[other]
            finish = start + moves[i]//STEPS[i]
            crossings = cumulative[finish] - cumulative[start]
            changed = piece[other] ^ piece[other + moves[i]]
            assert np.array_equal(crossings % 2, changed)
            assert crossings.sum() <= endpoints * P * multiplicity
            total_changes += int(changed.sum())
            mixed ^= changed
    assert np.array_equal(mixed, parity[:limit])
    assert 0 < mixed.sum() <= total_changes
    print("retained" if retain else "constant", "interior, parity hits, intervals, changed edges, max preimages",
          limit, int(mixed.sum()), total_intervals, total_changes,
          [int(np.bincount(x).max()) for x in corners])


def physical():
    high, low, slots, cap = 55535464, 55535465, 2**21-1, 95662144
    theta = 2**33 - F(3*2**34, 160)
    assert theta > 192 * (high + 35) * LOG_HI
    for width in (54, 176):
        orders = (high-1)//(36+width) - 1
        assert (orders+1)*(36+width) < high
        probability = 6*slots*F(2*(2*cap+1), 2**width)
        if width == 54:
            assert probability < F(".268")
        else:
            assert F(2*(2*cap+1), 2**width) < F(1, 2**146)
        print("common inert shift: width, orders, six-read upper", width, orders, float(probability))
    for d in (2, 10, 17, 192):
        bits = 70*d
        for loss in (53, 176, high - (2*bits + d + 70 + 64)):
            edge = 160 if loss == 176 else 64
            precision = bits + d + 70 + loss
            size = (high - bits - edge)//precision
            assert size > 0 and size*precision + bits + edge <= high
            assert d + 70 + loss < low
            budget_exp = loss - 26
            # M <= 2^budget_exp. Use the actual cap for the two fixed-loss cases.
            interval = F(cap, 2**loss) if loss <= 176 else F(1, 2**26)
            fraction = 2*(F(d, 2**edge) + interval)
            probability = 6*slots*fraction
            assert probability < F(".5")
            if loss == 176:
                assert fraction < F(1, 2**146)
            print("groups, orders, log weight, six-read upper",
                  d, d*size, 27 if loss <= 176 else budget_exp, float(probability))
    d, size, loss, edge = 192, 4036, 87, 128
    precision = 70*d + d + 36 + loss
    assert precision == 13755 and size*precision + 70*d + edge <= high
    refined = 12*slots*(F(d, 2**edge) + F(cap, 2**loss))
    assert refined < F(1, 2**35)
    print("retained residues, orders, capacity, six-read upper", d*size, cap, float(refined))


if __name__ == "__main__":
    check_crt()
    residue_maps()
    high_fiber()
    high_fiber(retain=True)
    physical()

