"""Exact success of an exchangeable noisy class-presence oracle."""

from argparse import ArgumentParser
from collections import Counter
from itertools import product
import json
from math import ceil, exp, expm1, log, log1p, prod
from pathlib import Path

import numpy as np

from prime_norm_window_wheel_quarticcodes import P, fifo, presence, q


TARGET = .5+float(fifo.LOSS)
LOW = float(17*q.EULER/fifo.strip.MAXIMUM)
POPULATION = fifo.strip.SURVIVORS


class Channel:
    def __init__(self, sizes, budget, p):
        self.sizes = sizes
        self.budget = budget
        self.p = p
        self.log_s = log1p(-p)
        self.chance = [-expm1(i*self.log_s) for i in range(budget+1)]
        self.groups = [(n, g, -expm1(n*self.log_s)) for n, g in sorted(sizes.items())]
        self.empty = sum(g*exp(n*self.log_s) for n, g in sizes.items())
        # If j < B positives were consumed, residual sizes > j must be negative.
        assert max(sizes) >= budget
        levels = []
        for n, g in sizes.items():
            for k in range(n, max(0, n-budget), -1):
                if k > max(sizes)-budget:
                    levels.extend([k]*min(g, budget))
        self.top = sorted(levels, reverse=True)[:budget]

    def fallback(self, r, f):
        result = [0.]
        for k in self.top:
            probability = self.p*(1-r)/((1-r)+(r-f)*exp(k*self.log_s)) if f < 1 else 0.
            result.append(result[-1]+(1-result[-1])*probability)
        return result

    def success(self, r, f):
        assert 0 <= f <= r <= 1
        b = self.budget
        if f == r:
            return self.chance[b]
        # live[j] = mass still below budget, having missed j earlier attempts.
        live = [1.]+[0.]*(b-1)
        hit = 0.
        for n, g, occupied in self.groups:
            if n >= b:
                break
            z = f+(r-f)*occupied
            partial = [r*x/z for x in self.chance[:n+1]]
            fail = f*(1-occupied)/z
            # Exact and upper-tail probabilities for the number of marks in this group.
            masses = [exp(g*log1p(-z))]
            tails = [-expm1(g*log1p(-z))]
            for j in range(1, min(g, (b-1)//n)+1):
                masses.append(masses[-1]*(g-j+1)*z/(j*(1-z)))
                tails.append(max(0., tails[-1]-masses[-1]))
            after = [0.]*b
            for used, weight in enumerate(live):
                if not weight:
                    continue
                for j in range(min(g, (b-1-used)//n)+1):
                    after[used+j*n] += weight*masses[j]
                    hit += weight*tails[j]*partial[min(n, b-used-j*n)]
                    weight *= fail
            live = after

        # Every remaining positive group can fill the rest of the budget.
        no_mark = 1.
        scale = 0.
        for n, g, occupied in self.groups:
            if n < b:
                continue
            z = f+(r-f)*occupied
            log_none = g*log1p(-z)
            scale += no_mark*(-expm1(log_none))*r/z
            no_mark *= exp(log_none)
        negative = self.fallback(r, f)
        for used, weight in enumerate(live):
            hit += weight*(scale*self.chance[b-used]+no_mark*negative[b-used])
        return hit

    def matrix_success(self, r, f):
        # Direct no-hit transition including budget exhaustion as an absorbing state.
        b = self.budget
        state = np.zeros(b+1)
        state[0] = 1.
        for n, g, occupied in self.groups:
            transition = np.zeros((b+1, b+1))
            transition[b, b] = 1.
            for used in range(b):
                take = min(b-used, n)
                empty_mark = f*exp(n*self.log_s)
                partial_miss = r*exp(take*self.log_s)*-expm1((n-take)*self.log_s)
                transition[used, used] = (1-r)*occupied+(1-f)*exp(n*self.log_s)
                transition[used, used+take] = empty_mark+partial_miss
            state = state@np.linalg.matrix_power(transition, g)
        negative = self.fallback(r, f)
        return 1-sum(value*(1-negative[b-j]) for j, value in enumerate(state))


def exhaustive(lengths, budget, p, r, f):
    # Sum over individual prime positions, then optimize all allocations for each alert vector.
    masks = range(1 << sum(lengths))
    positions = list(product(*(range(n+1) for n in lengths)))
    allocations = [draw for draw in positions if sum(draw) == budget]
    total = 0.
    for alerts in product((False, True), repeat=len(lengths)):
        scores = Counter()
        for mask in masks:
            probability = p**mask.bit_count()*(1-p)**(sum(lengths)-mask.bit_count())
            first, remaining = [], mask
            for n, alert in zip(lengths, alerts):
                block = remaining & ((1 << n)-1)
                remaining >>= n
                mark = r if block else f
                probability *= mark if alert else 1-mark
                first.append((block & -block).bit_length() if block else n+1)
            for draws in allocations:
                if any(x >= k for x, k in zip(draws, first)):
                    scores[draws] += probability
        total += max(scores.values(), default=0.)
    return total


def small_checks():
    count, error = 0, 0.
    for lengths in ((1, 2), (1, 1, 4), (1, 2, 3), (2, 2, 3)):
        for budget in range(1, max(lengths)+1):
            channel = Channel(Counter(lengths), budget, .18)
            for r, f in ((0., 0.), (1., 1.), (.3, .3), (1., 0.), (.7, 0.), (.8, .1), (1., .4)):
                truth = exhaustive(lengths, budget, channel.p, r, f)
                error = max(error, abs(truth-channel.success(r, f)),
                            abs(truth-channel.matrix_success(r, f)))
                count += 1
    assert error < 1e-12
    # Flagging the first member directly has the same average sensitivity but leaks location.
    p = .18
    hidden = Channel({2: 1}, 1, p).success(1/(2-p), 0.)
    revealed = 1-(1-p)**2
    assert hidden < revealed
    print("exhaustive, worst error, OR channel vs first-member leak", count, error, hidden, revealed)


def threshold(channel, sensitivity=None):
    if sensitivity is None:
        if channel.success(1., 0.) < TARGET:
            return None
        low, high = 0., 1.
        for _ in range(40):
            mid = (low+high)/2
            if channel.success(mid, 0.) >= TARGET:
                high = mid
            else:
                low = mid
        return high
    if channel.success(sensitivity, 0.) < TARGET:
        return None
    low, high = 0., 1e-5
    assert channel.success(sensitivity, high) < TARGET
    for _ in range(40):
        mid = (low+high)/2
        if channel.success(sensitivity, mid) >= TARGET:
            low = mid
        else:
            high = mid
    return low


def report(sizes, budget, p, main):
    channel = Channel(sizes, budget, p)
    assert abs(channel.success(1., 0.)-presence(sizes, budget, p)) < 1e-12
    r0 = threshold(channel)
    f0 = threshold(channel, 1.)
    print("B, p, r at f=0, f at r=1", budget, p, r0, f0)
    if not main:
        return
    max_error = 0.
    for r in (1., .95, .90, .85, .80):
        f = threshold(channel, r)
        if f is None:
            print("insufficient even at f=0", r, channel.success(r, 0.))
            continue
        score = channel.success(r, f)
        max_error = max(max_error, abs(score-channel.matrix_success(r, f)))
        assert abs(TARGET-score) < 1e-9
        print("r, maximum f, expected false marks, negatives for zero errors",
              r, f, channel.empty*f, ceil(log(.05)/log1p(-f)))
    assert max_error < 1e-8
    print("independent error, occupied cells, minimum positive validations",
          max_error, sum(sizes.values())-channel.empty, ceil(log(.05)/log(r0)))
    for f in (1e-6, 1e-5, 1e-4):
        print("perfect sensitivity, false mark risk, raw success", f, channel.success(1., f))
    s = 1-p
    ratio = p/(s*expm1(-log1p(-TARGET)/budget))
    lower = -expm1((log1p(-TARGET)-budget*log1p(-p))/POPULATION)/p
    print("universal f/r ceiling, r floor", ratio, lower)


def main():
    parser = ArgumentParser()
    parser.add_argument("histogram", type=Path)
    args = parser.parse_args()
    small_checks()
    data = json.loads(args.histogram.read_text())
    hist = {(row, bits): dict(entries) for row, bits, entries in data}
    for key, count in [((False, 24), 3795321), ((True, 20), 2860548)]:
        sizes = hist[key]
        assert sum(sizes.values()) == count and sum(n*g for n, g in sizes.items()) == POPULATION
        print("with rows and bit count", *key)
        for p in (P, LOW):
            for budget in ((11, 10, 12) if not key[0] else (11,)):
                report(sizes, budget, p, budget == 11)
    price, fixed = fifo.prices(24)
    allowance = float(q.YEAR-fixed-11*(price*(fifo.strip.MAXIMUM-2)+fifo.HANDOFF)-60)
    print("inference days, seconds per cell, per survivor", allowance/86400, allowance/3795321,
          allowance/POPULATION)


if __name__ == "__main__":
    main()
