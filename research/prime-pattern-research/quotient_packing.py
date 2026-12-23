"""Support of products of fresh short-prime inputs on one multiplicative path."""

from fractions import Fraction
from itertools import product
from math import comb

from cubic_short import BITS, X
from dyadic import N_BITS
from eta import SUPPLY


RADIUS = (N_BITS-2)//(2*BITS)
ATOM = Fraction(13400, X)


def ball(size, radius):
    return sum(comb(size-1, j)*comb(size-1+j, j)*comb(radius, j) for j in range(size))


def verify():
    total = 0
    for size in range(1, 6):
        for radius in range(5):
            direct = sum(sum(v) == 0 and sum(map(abs, v)) <= 2*radius
                         for v in product(range(-radius, radius+1), repeat=size))
            assert direct == ball(size, radius)
            total += 1
    print("lattice comparisons, target radius", total, RADIUS)


def support(gates):
    limit = 1 << gates
    sizes = []
    while True:
        cost = ball(len(sizes)+1, RADIUS)
        if cost > limit:
            return sizes
        sizes.append(cost)


def ranks(gates, maximum):
    costs = support(gates)
    states = {1: 1}
    for rank in range(1, maximum+1):
        candidates = {}
        for old, spent in states.items():
            for size, cost in enumerate(costs, 1):
                if spent*cost > 1 << gates:
                    break
                score = size*old
                candidates[score] = min(candidates.get(score, 1 << gates), spent*cost)
        # Keep the least cost per score and discard states dominated by a larger score.
        states = {}
        best = (1 << gates)+1
        for score, cost in sorted(candidates.items(), reverse=True):
            if cost < best:
                states[score] = cost
                best = cost
        yield rank, max(states)


def budgets():
    for gates in (300, 320, 395, 600, 1000):
        count = len(support(gates))
        print("gates, one-coordinate support, bits of next ball",
              gates, count, ball(count+1, RADIUS).bit_length())
    for rank, size in ranks(300, 16):
        chance = SUPPLY*size*ATOM**rank
        bits = chance.denominator.bit_length()-chance.numerator.bit_length()-1
        assert chance < Fraction(1, 2**bits)
        print("rank, joint support, all-position suppression bits", rank, size, bits)
    for slots in (1, 2, 3, 4):
        bound = 2**300*ATOM**slots
        print("geometric codimension, per-position bound", slots, float(min(1, bound)))


if __name__ == "__main__":
    verify()
    budgets()
