"""Recheck within-family oracle test floors from the public 42-bit records."""

from argparse import ArgumentParser
from array import array
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from math import ceil, comb, factorial, floor
from pathlib import Path
from struct import Struct


RECORD = Struct("<6H")
PREFIX = 3_418_894
FULL = 3_603_715
CHECKPOINTS = (
    (PREFIX, 812_599, 21, "1caa66d8d5b3ec2727d1d38b290efcb8a1863df25da0f91231cfcf1a6975084c"),
    (FULL, 815_023, 27, "7c6f842d7df90e9a85b52c13fb00b14f83c5429354f71f489bda2cff817a309f"),
)
# Hypothetical caps on the family probability per original candidate.
UNIT = Fraction("1.781072417990198") / 333_192_839
SHALLOW = UNIT * 42
DEEP = UNIT * Fraction("82.6875")


def histograms(path):
    """Index each sorted five-set by combinadic rank and record the d bits."""
    table = [[comb(i, j) for i in range(58)] for j in range(1, 6)]
    first, second, third, fourth, fifth = table
    allowed = [d for d in range(458, 639, 2) if d % 3]
    bits = {d: 1 << i for i, d in enumerate(allowed)}
    masks = array("Q", [0]) * comb(58, 5)
    digest = sha256()
    count = 0
    with path.open("rb") as source:
        for end, families, maximum, expected in CHECKPOINTS:
            while count < end:
                length = min(65_536, end - count)
                data = source.read(length * RECORD.size)
                assert len(data) == length * RECORD.size
                digest.update(data)
                for d, a, b, c, e, f in RECORD.iter_unpack(data):
                    assert a < b < c < e < f < 58 and d in bits
                    rank = first[a] + second[b] + third[c] + fourth[e] + fifth[f]
                    mask = masks[rank]
                    assert not mask & bits[d]
                    masks[rank] = mask | bits[d]
                count += length
            assert digest.hexdigest() == expected
            hist = Counter(mask.bit_count() for mask in masks if mask)
            assert sum(hist.values()) == families and max(hist) == maximum
            assert sum(m * n for m, n in hist.items()) == end
            if end == FULL:
                assert not source.read(1)
                assert sum(m**2 * n for m, n in hist.items()) == 25_642_389
                assert sum(m**4 * n for m, n in hist.items()) == 3_330_926_325
            print("Records, families, digest", end, families, digest.hexdigest())
            print("Histogram starting at 1", [hist[m] for m in range(1, maximum + 1)])
            yield hist


def log_bounds(value):
    """Bound log(value) using 2 atanh(x) with a geometric remainder."""
    x = (value - 1) / (value + 1)
    assert 0 < x <= Fraction(1, 3)
    terms = 32 if x > Fraction(1, 1_000) else 5
    lower = 2 * sum(x**j / j for j in range(1, 2 * terms, 2))
    tail = 2 * x**(2 * terms + 1) / ((2 * terms + 1) * (1 - x*x))
    scale = 10**30
    return Fraction(floor(lower * scale), scale), Fraction(ceil((lower + tail) * scale), scale)


def allocation(widths, jobs):
    """Fill the largest families first, including a possible fractional tier."""
    for m, width in widths:
        take = min(jobs, width)
        yield m, take
        jobs -= take
        if not jobs:
            break


def exposure(widths, jobs, rates):
    return sum(take * rates[m] for m, take in allocation(widths, jobs))


def crossing(widths, rates, target):
    jobs = 0
    for m, width in widths:
        rate = rates[m]
        if target <= rate * width:
            return ceil(jobs + target / rate)
        jobs += width
        target -= rate * width
    raise ValueError("The inventory cannot reach the threshold")


def verify_floor(widths, name, low_rates, high_rates, threshold):
    lower, upper = threshold
    jobs = crossing(widths, high_rates, lower)
    before = exposure(widths, jobs - 1, high_rates)
    after = exposure(widths, jobs, low_rates)
    assert before < lower <= upper <= after
    print(name, "minimum", jobs, "exposure before/after",
          f"{float(before):.15f}", f"{float(after):.15f}")


def product_probability(widths, low_rates, high_rates):
    """Enclose 1-exp(-H) by alternating partial sums at the hazard endpoints."""
    low = exposure(widths, 14, low_rates)
    high = exposure(widths, 14, high_rates)
    assert 0 < low <= high < 1
    lower = -sum((-low)**j / factorial(j) for j in range(1, 7))
    upper = -sum((-high)**j / factorial(j) for j in range(1, 8))
    scale = 10**20
    digits = floor(lower * scale)
    assert digits == floor(upper * scale)
    return f"0.{digits:020d}"


def multiplier_floor(widths, name, payoff, threshold):
    """Raise only the posterior cap. Certify the first integer passing the bound."""
    # The new widths are divided by R. In original width units, the budget
    # becomes 14 R and payoff(R q) / R increases by convexity from zero.
    def score(multiplier):
        low = high = 0
        for m, take in allocation(widths, 14 * multiplier):
            cap = m * DEEP * multiplier
            assert cap < Fraction(45, 100)
            lower, upper = payoff(cap)
            low += take * lower / multiplier
            high += take * upper / multiplier
        return low, high

    left, right = 9_000, 22_000
    before = score(left)[1]
    after = score(right)[0]
    assert before < threshold[0] <= threshold[1] <= after
    while right - left > 1:
        middle = (left + right) // 2
        lower, upper = score(middle)
        if upper < threshold[0]:
            left, before = middle, upper
        else:
            assert lower >= threshold[1]
            right, after = middle, lower
    print("14 attempts", name, "minimum R", right, "exposure before/after",
          f"{float(before):.15f}", f"{float(after):.15f}")


def verify(hist):
    masses = {m: m * DEEP for m in hist}
    hazards = {m: log_bounds(1 / (1 - rate)) for m, rate in masses.items()}
    low = {m: bounds[0] for m, bounds in hazards.items()}
    high = {m: bounds[1] for m, bounds in hazards.items()}
    assert SHALLOW / DEEP == Fraction(32, 63)
    half = (Fraction(1, 2), Fraction(1, 2))
    log_two = log_bounds(Fraction(2))
    # For either convex payoff g(q), the chord from 0 to m*DEEP bounds
    # expected payoff by g(m*DEEP) times the prior/posterior cap ratio.
    for model, prior in (("both caps", SHALLOW), ("posterior only", DEEP)):
        widths = [(m, hist[m] * prior / DEEP) for m in sorted(hist, reverse=True)]
        print(model)
        verify_floor(widths, "union", masses, masses, half)
        verify_floor(widths, "hazard", low, high, log_two)
        print("14 attempts, multiplicity and width", [(m, str(k)) for m, k in allocation(widths, 14)])
        print("14 union bound", exposure(widths, 14, masses))
        print("14 product-law bound, first 20 decimal places", product_probability(widths, low, high))
        if prior == SHALLOW:
            multiplier_floor(widths, "union", lambda q: (q, q), half)
            multiplier_floor(widths, "hazard", lambda q: log_bounds(1 / (1 - q)), log_two)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions to verify the record stream and thresholds")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("records", type=Path, help="Ranked rows.bin from gfn_family_repartition_inputs.py")
    for histogram in histograms(parser.parse_args().records):
        verify(histogram)
