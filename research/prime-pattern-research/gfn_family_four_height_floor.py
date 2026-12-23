"""Reprice the two published GFN inventories with an inverse-height sensitivity."""

from argparse import ArgumentParser
from bisect import bisect_left
from contextlib import redirect_stdout
from dataclasses import dataclass
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from hashlib import sha256
from itertools import accumulate, pairwise, product
from pathlib import Path
from typing import Callable

from flint import arb, ctx
import numpy as np

import gfn_family_four_joint as joint
import gfn_family_intervals as incumbent
from gfn_family_four_choice import charge
from gfn_family_four_even_order_check import census, fees, variance_rate
from gfn_family_four_twist_cost import TARGET, height
from mersenne_guarded_replay import RACE


H = 333_192_839
N = 1 << 21
FOUR_WINDOWS = 1 << 39
FOUR_LOSS = D(10)
BLOCK = 1024
YEAR = incumbent.YEAR
SCREEN = joint.square.grid
MENU = incumbent.menu


def staircase(endpoints, values):
    """Integrate a step function whose ith weight applies through endpoints[i]."""
    starts = [0, *endpoints[:-1]]
    total = list(accumulate(((end-start)*v for start, end, v in
                             zip(starts, endpoints, values, strict=True)), initial=0))

    def prefix(k):
        i = bisect_left(endpoints, k)
        return total[i]+(k-starts[i])*values[i]

    return prefix


def distinct(heights):
    """Select the tallest distinct jobs even if every one can survive."""
    ranked = np.sort(heights)[::-1]
    totals = ranked.cumsum(dtype=np.int64)
    return lambda k: int(totals[k-1])


def layered_credit(gains, counts, floors, error):
    """Integrate lower counts of short jobs over the distinct height thresholds."""
    levels = np.unique(gains)
    increments = np.diff(levels, prepend=0)
    tall = np.cumsum(np.where(gains < levels[:, None], counts, 0), axis=1)

    def guaranteed(k):
        retained = np.minimum(k, floors)
        short = np.maximum(0, (retained-tall).max(axis=1)-error)
        return int(increments @ short)

    return guaranteed


def price_bound(keys, primary, jobs):
    """Check the best single price multiplier even with zero missing jobs."""
    with redirect_stdout(None):
        credits = joint.primary.reductions()
    points = [(charge(*key, credits), H-key[1]-39) for key in keys]
    assert points == sorted(points)
    hull = []
    for x, y in points:
        while len(hull) > 1:
            (a, b), (c, d) = hull[-2:]
            if (d-b)*(x-c) < (y-d)*(c-a):
                break
            hull.pop()
        hull.append((x, y))
    mean = F(1000*primary(jobs), jobs)
    (x, y), (a, b) = next(pair for pair in pairwise(hull) if pair[0][0] <= mean <= pair[1][0])
    slope = F(y-b)/(a-x)
    assert slope >= 0
    optimal = y - slope*(mean-x)
    assert optimal == min(g + slope*(cost-mean) for cost, g in points)
    rates = (joint.square.RATE, MENU.PLAIN_K, MENU.MIXED, MENU.PLAIN)
    trials = [min(g+(cost-mean)/(r*m) for cost, g in points)
              for r, m in zip(rates, joint.MIXED_TRIAL, strict=True)]
    assert max(trials) <= optimal
    print("Single price bound, quota, four rates, optimum bits/job",
          jobs, *(round(float(x), 3) for x in (*trials, optimal)))


def gain_bound(p, k, fill, credit, maximum):
    """Lower bound under independent replacement using the expected height credit."""
    miss = (1-p)**k
    extra = p/(H*(1-p))
    cap = k*maximum
    assert 0 <= credit <= cap
    return fill*(1-miss) + miss*(1-(-extra*cap).exp())*credit/cap


@dataclass
class Inventory:
    bits: D
    debit: D
    shortest: int
    tallest_sum: Callable[[int], int]
    shortage: D
    credits: Callable[[int], D]

    def prefix_floor(self, p, k, fill, method):
        floor = fill*(1-(1-p)**k)
        if method in ("tallest", "prefix"):
            padded = 1-(1-p*H*k/self.tallest_sum(k))**k - self.shortage*p*H/self.shortest
            floor = max(floor, padded)
        if method == "prefix":
            floor = max(floor, gain_bound(p, k, fill, self.credits(k), H-self.shortest))
        return floor

    def scores(self, n, density, method):
        p = SCREEN.PROBABILITY*density*self.bits
        fill = 1-self.shortage/n
        result = D(0)
        for weight, k in joint.primary.risks(n):
            result += weight*self.prefix_floor(p, k, fill, method)
        return result-self.debit

    def crossing(self, density, reference, method):
        def score(n):
            return self.scores(n, density, method)

        left, right = reference-6000, reference+2
        assert score(left) < TARGET <= score(right)
        while right-left > 1:
            n = (left+right)//2
            if score(n) >= TARGET:
                right = n
            else:
                left = n
        before, after = score(left), score(right)
        assert before < TARGET <= after
        print(method, "jobs, grants, previous, score", right, joint.primary.grants(right),
              round(before, 16), round(after, 16))
        return right


def bit_lengths(columns, rows, cells):
    """Use two downward rounded log terms and exclude any possible carry."""
    scale = 1 << 32
    log2 = arb(2).log()

    def down(x):
        return int((N*scale*arb(x).log()/log2).floor().unique_fmpz())

    left = np.array([down(r.key) for r in rows], dtype=np.int64)
    right = np.array([down(x) for x, _ in columns], dtype=np.int64)
    assert int(left.max())+int(right.max()) < 1 << 63
    bits = np.empty(len(cells), dtype=np.int32)
    for start in range(0, len(cells), 100_000):
        section = slice(start, start+100_000)
        i, j = np.divmod(cells[section], len(columns))
        values = left[i]+right[j]
        assert np.all(values % scale < scale-1)
        bits[section] = 1+(values >> 32)
    assert bits.min() >= 332_192_807 and bits.max() <= 332_825_253
    return bits


def b_inventory():
    with redirect_stdout(None):
        columns, rows, cells, keys = MENU.prefix.inventory()
        groups = incumbent.coverage.classes(columns, rows, cells, keys)
        rebates = incumbent.reductions(incumbent.check_counts(), 5)
    bits = bit_lengths(columns, rows, cells)
    low, high = int(bits.min()), int(bits.max())
    print("B height extremes", low, high)
    # The shortest screen needs the largest final block at the same released rank.
    endings = incumbent.coverage.deadlines(MENU.grid.OLD[0], MENU.RANK)
    ranks = [rank for _, rank in endings]
    shortage = MENU.blocks.loss(incumbent.PLANS[D(1)].jobs)
    maxima = np.maximum.accumulate(bits)
    endpoints = list(accumulate(size for size, _ in endings))
    credits = staircase(endpoints, [H-int(maxima[r-1]) for r in ranks])
    limit = H-low

    def guaranteed(k):
        return max(D(0), credits(k)-shortage*limit)

    windows = incumbent.WINDOWS
    data = Inventory(MENU.grid.BITS(windows), SCREEN.DEBIT+D(3)/((windows << 22)-1),
                     low, distinct(bits), shortage, guaranteed)
    reduced = keys-rebates[groups]

    def bill(jobs, windows=incumbent.WINDOWS):
        limits = incumbent.coverage.deadlines(jobs, MENU.RANK)
        assert [r for _, r in limits] == ranks and MENU.blocks.loss(jobs) == shortage
        grants = joint.primary.grants(jobs)
        plan = MENU.grid.depth.Plan("B", windows, jobs, grants, D(0), D(0), D(0))
        amount = incumbent.prior.forward(reduced, groups, limits)[0]
        full = MENU.charge(plan, incumbent.prior.TARIFF, distinct=True)
        return joint.decimal(amount+full)

    return data, bill


def fourth_heights(live):
    """Bound the sum of the tallest distinct jobs by descending rank blocks."""
    low, high = height(live[0])+1, height(live[-1])+1
    assert (low, high) == (332_193_014, 333_190_974)
    lengths = [height(z)+1 for z in live[::-BLOCK]]
    tallest = staircase([BLOCK*(i+1) for i in range(len(lengths))], lengths)
    return low, high, tallest


def fourth_inventory(paths):
    for path, digest in zip(paths[1:], joint.order.RANKS, strict=True):
        assert sha256(path.read_bytes()).hexdigest() == digest
    with redirect_stdout(None):
        keys, floors, primary = joint.independent.verify_order(paths)
        counts, _ = census(paths[0], paths[1:])
    live = np.memmap(paths[0], mode="r", dtype="<u8")
    low, high, tallest = fourth_heights(live)
    # Each class encloses floor(log2(C^N))-38. Its actual height is at most top+39.
    gains = list(accumulate((H-top-39 for _, top, _ in keys), min))
    credit = staircase(floors, gains)
    prefix_error = (len(live)*variance_rate()).sqrt()/2
    assert prefix_error < 946 and floors[-1] == 1_844_326
    print("Fourth height extremes, worst prefix deviation", low, high, round(prefix_error, 6))
    layers = layered_credit(np.array([H-top-39 for _, top, _ in keys]),
                            np.array([counts[key] for key in keys]), np.array(floors), 956)
    for n in (1_539_276, 1_554_825):
        price_bound(keys, primary, n)
        print("Simple and layered credits per job", n,
              round((credit(n)-gains[0]*956)/n, 3), round(layers(n)/n, 3))

    def guaranteed(k):
        return max(D(layers(k)), credit(k) - gains[0]*(prefix_error+FOUR_LOSS))

    debit = SCREEN.DEBIT+D(256)/((FOUR_WINDOWS << 22)-1)
    data = Inventory(D(85), debit, low, tallest, FOUR_LOSS, guaranteed)

    def bill(jobs):
        grants = joint.primary.grants(jobs)
        # All late work is charged separately. The old fee includes raw mixed retries.
        amount = 1000*primary(jobs)+fees(jobs, grants, joint.depth.EARLY)
        raw = max(joint.square.menu.MIXED, joint.square.menu.PLAIN)
        assert raw == joint.square.menu.MIXED
        extra = joint.square.PREMIUM*grants*incumbent.SPAN*raw*(joint.OLD-1)
        return amount+joint.decimal(extra)

    return data, bill


def controls():
    """Exhaustive short lists include missing jobs and out-of-order heights."""
    p = D(".07")
    cases = 0
    for raw in product((1, 100_000, 800_000), repeat=4):
        steps = list(accumulate(raw, min))
        for flags in product((0, 1), repeat=4):
            actual = [d for d, present in zip(raw, flags, strict=True) if present]
            seen = list(accumulate(flags))
            price = staircase(seen, steps)
            layers = layered_credit(np.array(raw), np.ones(4, dtype=np.int64),
                                    np.array(seen), 0)
            for k in range(1, 5):
                available = min(k, len(actual))
                assert layers(k) <= sum(actual[:k])
                if available:
                    assert price(available) <= sum(actual[:k])
                fill = D(available)/k
                gain = gain_bound(p, k, fill, D(sum(actual[:k])), max(raw))
                miss = D(1)
                for d in actual[:k]:
                    miss *= 1-p*H/(H-d)
                total = k*H-sum(sorted(raw)[:k])
                padded = 1-(1-p*H*k/total)**k - (k-available)*p*H/(H-max(raw))
                assert max(gain, padded) <= 1-miss+D("1e-50")
                cases += 1
    print("Short prefix checks", cases)


def compare(paths, race):
    controls()
    methods = ("uniform", "tallest", "prefix")
    reference = incumbent.PLANS[D(1)].jobs
    data, bill = b_inventory()
    b_jobs = [data.crossing(D(1), reference, method) for method in methods]
    # The previously reported target was rounded to 15 decimal places.
    old_score = data.scores(reference, D(1), "uniform")
    assert round(old_score, 15) == TARGET and b_jobs[0] == reference+1
    original = bill(reference)/YEAR
    assert round(original, 6) == D("93490.705158")
    print("B published quota, unrounded delivery and price", reference, old_score, round(original, 6))
    b_ms = [bill(n) for n in b_jobs]
    print("B global T4-years", *(round(x/YEAR, 6) for x in b_ms))
    del data, bill

    screens = [joint.Screen("portable", joint.UNIFORM, joint.depth.WIDTH),
               joint.Screen("wide", joint.UNIFORM, joint.WIDE)]
    if race.is_dir():
        with redirect_stdout(None):
            peaks, _ = joint.receipts(race)
        screens.append(joint.Screen("strata", peaks, joint.WIDE))
    original_b = screens[0].charge(incumbent.WINDOWS, False)
    data, bill = fourth_inventory(paths)
    for density, original, forecast in ((D(1), 1_539_276, 1_538_011),
                                        (D(".99"), 1_554_825, 1_553_539)):
        print("Fourth yield", density)
        jobs = [data.crossing(density, original, method) for method in methods]
        assert jobs[:2] == [original, forecast]
        costs = [bill(n) for n in jobs]
        for screen in screens:
            delta = joint.decimal(screen.charge(incumbent.WINDOWS, False) - original_b)
            late = joint.decimal(screen.charge(FOUR_WINDOWS))
            for label, b, f in zip(methods, b_ms, costs, strict=True):
                baseline = (b+delta)/YEAR
                proposal = (f+late)/YEAR
                print(screen.label, label, "B, fourth, saving %, speedup",
                      round(baseline, 6), round(proposal, 6), round(100*(1-proposal/baseline), 7),
                      round(baseline/proposal, 8))
                if density == D(".99") and label == "uniform":
                    if screen.label == "strata":
                        assert round(proposal, 6) == D("92305.684199")
                    if screen.label == "wide":
                        assert round(proposal, 3) == D("92479.565")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep inventory and delivery checks enabled")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("paths", nargs=3, type=Path, help="live.bin ranks.bin check-ranks.bin")
    parser.add_argument("--race", type=Path, default=RACE, help="three optional published timing receipts")
    args = parser.parse_args()
    with localcontext() as context, ctx.workprec(224):
        context.prec = 70
        compare(args.paths, args.race)
