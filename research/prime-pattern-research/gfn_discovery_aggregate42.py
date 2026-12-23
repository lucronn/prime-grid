"""Check transfer from the shallower prime rate through the late sign band."""

from decimal import Decimal as D, localcontext
from hashlib import sha256

from flint import arb, ctx
import numpy as np

import gfn_discovery_prefix42 as prefix
from gfn_aligned_supply import HIGH
from gfn_discovery_compact42 import SHALLOW, WINDOWS, blocks
from gfn_discovery_compact42_cap import K0, K1, PROPOSALS, compatible_counts, minimum, proposals
from gfn_discovery_parity_inventory import STEP
from gfn_quarter_grh import kernel_bound


BASE = prefix.CASES[D(1)][0]
SHORTEST = BASE - max(blocks.RECOVERY.GAPS)
SEED = 202612228231


def sampled_mass(total, size):
    """Invert one upper-tail bound for the least compatible fixed subset."""
    observed = arb(total) / size

    def deviance(limit):
        return observed * (observed / limit).log() - observed + limit

    lower = total // size
    while lower > 1 and deviance(lower) < 27:
        lower -= 1
    assert 1 < lower < total // size
    assert deviance(lower) >= 27 and deviance(lower + 1) < 27
    mass = D(lower * (K1 - K0)) / (K0 * PROPOSALS)
    print("Subset, count sum, mean, lower count, mass", size, total, observed.str(16),
          lower, round(mass, 16))
    return mass


def aggregate(columns, rows, cells):
    samples = proposals(SEED)
    counts = compatible_counts(columns, rows, samples).ravel()[cells]
    counts.sort()
    assert len(counts) == prefix.SIZE42
    # Independent Euler-power replay, sorted counts on the 42-bit population.
    digest = sha256(counts.astype("<u2", copy=False)).hexdigest()
    assert digest == "3e13fd31380a841107848604ce6ff006876d85462633e95b1bb938cc1167e8e9"
    print("All sign counts, minimum, last in subset, maximum, sum", len(counts),
          counts[0], counts[SHORTEST - 1], counts[-1], counts.sum())
    return sampled_mass(int(counts[0]), 1), sampled_mass(int(counts[:SHORTEST].sum()), SHORTEST)


def grh_loss():
    """Check the inward-ramp bound conditional on RH and Dirichlet GRH."""
    assert HIGH < 1 << 159 and STEP == 1 << 22
    x, y = arb(STEP * K0), arb(STEP * K1)
    h = arb(1) / 10_000
    z = y * (-h).exp()
    assert x * h.exp() < z
    # Ordinary mean log conductor 21 log 2, twists below 181 log 2.
    coefficient = kernel_bound(h, STEP, 101 * arb(2).log())
    zeros = STEP * sum(coefficient / (t.sqrt() * t.log())
                       + 1 / (t * t.log() * (1 - t**-2)) for t in (x, z))
    ramps = h * (1 / x.log() + 1 / z.log()) / 2
    powers = 2 * STEP / x + 2 / x.sqrt() + 3 * STEP / x.root(3)**2 + 2 / x
    loss = zeros + ramps + powers
    print("Conditional kernel, total loss, mass floor", coefficient.str(16), loss.str(16),
          ((y.log() / x.log()).log() - loss).str(16))
    assert loss < arb("0.000029494")
    return D("0.000029494")


def check_prefixes(jobs, density):
    p0 = blocks.depth.GRID.PROBABILITY * blocks.depth.depth(SHALLOW)
    p = blocks.depth.GRID.PROBABILITY * blocks.depth.depth(WINDOWS) * density
    assert p0 <= p and p0 * (K1 - 1) < K0 - 1
    assert (1 - (1 - p0)**SHORTEST) / SHORTEST >= (1 - (1 - p)**jobs) / jobs
    fill = 1 - blocks.loss(jobs) / jobs
    gross = fill * (1 - (1 - p)**jobs)
    recovery = blocks.RECOVERY
    upper = p * recovery.height.HEIGHT / recovery.height.MINIMUM
    for gap in recovery.GAPS:
        assert jobs - gap >= SHORTEST
        chord = fill * (1 - (1 - p)**(jobs - gap))
        used = recovery.prefix_floor(jobs, gap, p, upper, fill, gross)
        assert abs(chord - used) < D("1e-55")


def quote(keys, name, density, target, *, sampled=False):
    debit = (-D(27)).exp() if sampled else D(0)

    def score(n):
        return blocks.delivery(n, density, WINDOWS)[0] - debit

    lo, hi = BASE, 1_600_000
    while lo < hi:
        mid = (lo + hi) // 2
        if score(mid) < target:
            lo = mid + 1
        else:
            hi = mid
    jobs = lo
    net = score(jobs)
    assert net >= target
    if jobs > BASE:
        previous = score(jobs - 1)
        assert previous < target
        print("Previous and selected margins", round(previous - target, 15),
              round(net - target, 15))
    check_prefixes(jobs, density)
    limits = prefix.limits(BASE)
    last, rank = limits[-1]
    limits[-1] = last + jobs - BASE, rank
    assert len(limits) == 16 and rank == 3_418_894
    # The weakest of the 22 independently replayed rank floors exceeds .489.
    cumulative = 0
    for count, stop in limits:
        cumulative += count
        assert 489 * stop >= 1000 * (cumulative + blocks.MARGIN)
    assert cumulative == jobs
    grants = blocks.delivery(jobs, density, WINDOWS)[1]
    work = tuple(blocks.amount(total, jobs) for total in blocks.ceilings(keys, limits))
    # The nominal physical tariff is shared by all transfer scenarios.
    prices = prefix.costs(D(1), WINDOWS, jobs, grants, net, work, True)
    extra = D(86400) / prefix.YEAR if sampled else D(0)
    prices = tuple(cost + extra for cost in prices)
    print(name, "relative rate, jobs, grants, score", round(density, 12),
          jobs, grants, round(net, 15))
    print("Years ordinary, screen stress, power stress, both", *(round(x, 9) for x in prices))
    return prices


def main():
    if not __debug__:
        raise RuntimeError("Enable the sign, prefix and price checks")
    with localcontext() as decimal, ctx.workprec(224):
        decimal.prec = 60
        assert SHORTEST == 791_069
        target = blocks.delivery(BASE, D(1), WINDOWS)[0]
        columns, rows, cells, keys = prefix.inventory()
        baseline = quote(keys, "Current", D(1), target)
        assert round(baseline[0], 6) == D("95750.485438")
        reference = D("112524.691365")
        arithmetic = (baseline[2] - baseline[0]) / D(".05")
        slowdown = (reference - baseline[0]) / arithmetic
        print("Arithmetic years, extra time and throughput loss at old budget, projected saving",
              round(arithmetic, 6), round(slowdown, 9), round(slowdown / (1 + slowdown), 9),
              round(1 - baseline[0] / reference, 9))
        for rate in (D(".99"), D(".95")):
            print("Fixed count, density, delivery", BASE, rate,
                  round(blocks.delivery(BASE, rate, WINDOWS)[0], 12))

        ratio = blocks.depth.depth(SHALLOW) / blocks.depth.depth(WINDOWS)
        worst = sampled_mass(minimum(columns, rows), 1)
        fresh_minimum, mean = aggregate(columns, rows, cells)
        for name, mass in (("Archived minimum", worst), ("Fresh minimum control", fresh_minimum),
                           ("Aggregate", mean)):
            quote(keys, name, ratio * mass.exp(), target, sampled=True)
        quote(keys, "RH and GRH", (-grh_loss()).exp(), target)


if __name__ == "__main__":
    main()
