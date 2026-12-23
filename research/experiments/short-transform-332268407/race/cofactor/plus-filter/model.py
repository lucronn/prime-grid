"""One-pass P+1 and repeated ECM after trial factoring and a P-1 screen.

This is a smoothness and operation-count model, not a factor search.
Assume the Poisson intensity of candidate factors in a bit slice is dx/x.
Thin it by P-1 failure, then by P+1 or ECM hits at the same factor size.
Only ECM gets new independent orders for subsequent curves.
"""
import json
from math import exp, expm1, log, log2
from pathlib import Path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
RACE = HERE.parents[1]
SOURCE = RACE.parents[1] / "prime-candidate-shortcut/20261215/pm1prob.c"
sys.path.insert(0, str(Path.home() / "Projects/eff-prime-search"))
from rank_public_effort import dickman_rho, pm1_model


PRIME95 = "https://github.com/gwoltman/Prime95/blob/17537963b3cbdc5722ee6ae775c929a6238474df/ecm.cpp"
ECM = "https://github.com/sethtroisi/gmp-ecm/blob/8ea5e214fdf2f0ddf9415141b8dc039ed6f5874e/"
RHO = dickman_rho(SOURCE)
ARGUMENTS = np.arange(20, 142) / 20.0
TAB = np.array([RHO(float(x)) for x in ARGUMENTS])
MIDPOINTS = (np.arange(20) + 0.5) / 20


def chance(bits, smooth_bits, b1, b2):
    """Dickman rho plus the single-large-prime integral in Prime95 pm1prob.c."""
    u = (bits - smooth_bits) / log2(b1)
    beta = log2(b2) / log2(b1)
    if min(u) < beta + 1:
        raise ValueError("rho below one needs a different interpolation")
    value = np.interp(u, ARGUMENTS, TAB, right=0.0)
    if b2 > b1:
        v = 1 + MIDPOINTS * (beta - 1)
        values = np.interp(u[:, None] - v, ARGUMENTS, TAB, right=0.0)
        value += (beta - 1) * np.mean(values / v, axis=1)
    return value


def survived(tf, stride, b1, b2):
    starts = np.arange(tf, 256, 0.25)
    bits = starts + log2((1 + 2**0.25) / 2)
    # P-1 may need rho below 1 for the smooth remainder, so handle it
    # directly rather than interpolating the sampled table used elsewhere.
    u = (bits - log2(stride)) / log2(b1)
    beta = log2(b2) / log2(b1)
    step = (beta - 1) / 20
    points = 1 + MIDPOINTS * (beta - 1)
    found = np.array([RHO(x) + step * sum(RHO(x - v) / v for v in points) for x in u])
    rate = 1 / (4 * starts + 0.5)
    baseline = pm1_model(SOURCE)(stride // 2, tf, b1, b2)
    if abs(exp(-sum(rate * found)) - baseline) > 8e-6:
        raise ValueError("P-1 survival does not match project model")
    return bits, rate * (1 - found)


def estimate(bits, rate, steps, method, b1, b2):
    # Suyama smoothness credit comes from GMP-ECM. For 2/7 only q=5 mod 6
    # has nonsquare discriminant. Keep the same smoothness boost as for
    # generic eligible primes even though GFN q+1 has only one power of 2.
    if method == "P+1":
        credit, fraction, s1 = 2.05093 / log(2), 0.5, 1.44 * 1.52
    elif method == "P+1 optimistic":
        credit, fraction, s1 = 2.05093 / log(2), 1.0, 1.44 * 1.52
    elif method == "ECM":
        credit, fraction, s1 = 3.134 / log(2), 1.0, 21.95 / 2
    else:
        raise ValueError(method)
    # Favorable proxy for ordinary pairing: two primes per product, one
    # square per product. Skip giant steps, setup, GCDs, I/O and checking.
    # Include the small benefit of stopping after a stage-one success.
    first = chance(bits, credit, b1, b1) * fraction
    both = chance(bits, credit, b1, b2) * fraction
    chance_any = -expm1(-float(np.sum(rate * both)))
    stage_one = s1 * b1 / steps
    stage_two = (b2 - b1) / (2 * log(b2) * steps)
    cost = stage_one + exp(-float(np.sum(rate * first))) * stage_two
    return dict(b1=b1, b2=b2, rejection=chance_any, cost=cost, saving=chance_any - cost,
                stage_one_cost=stage_one, stage_two_cost=stage_two), first, both


def repeats(rate, row, first, both):
    """Average cost to success or a full test, in units of one full test."""
    remaining = rate.copy()
    reached = 1.0
    spent = 0.0
    for i in range(10000):
        c = row["stage_one_cost"] + exp(-float(np.sum(remaining * first))) * row["stage_two_cost"]
        marginal = -expm1(-float(np.sum(remaining * both)))
        if c >= marginal:
            return dict(curves=i, rejection=1-reached, cost=spent, saving=1-reached-spent)
        spent += reached * c
        reached *= 1 - marginal
        remaining *= 1 - both
    raise ValueError("curve count did not converge")


def scenario(tf, stride, p1, p2, steps):
    bits, weight = survived(tf, stride, p1, p2)
    b1s = (500, 1000, 2000, 3000, 5000, 7500, 10000, 11000, 15000, 20000, 30000,
           50000, 75000, 100000, 150000, 250000, 500000, 1000000, 1500000, 3000000)
    ratios = (1, 2, 5, 10, 20, 30, 50, 75, 100, 150, 200, 300, 500, 1000, 2000)
    published = {(11000, 1900000), (50000, 13000000), (250000, 130000000),
                 (1000000, 1000000000), (3000000, 5700000000)}
    bounds = sorted({(a, a * r) for a in b1s for r in ratios} | published)
    result = {}
    for method in ("P+1", "P+1 optimistic", "ECM"):
        records = []
        for b1, b2 in bounds:
            row, first, both = estimate(bits, weight, steps, method, b1, b2)
            if method == "ECM":
                row["repeat"] = repeats(weight, row, first, both)
            records.append(row)
        result[method] = dict(
            best_single=max(records, key=lambda r: r["saving"]),
            best_hit_per_cost=max(records, key=lambda r: r["rejection"] / r["cost"]),
            published_bounds=[r for r in records if (r["b1"], r["b2"]) in published])
        if method == "ECM":
            result[method]["best_repeated"] = max(records, key=lambda r: r["repeat"]["saving"])
    return dict(tf=tf, stride=stride, pm1=[p1, p2], steps=steps, plans=len(bounds), estimates=result)


if __name__ == "__main__":
    gfn = json.loads((RACE / "quartets/odds/next/comparison.json").read_text())
    candidate, pm1 = gfn["candidate"], gfn["screening"]
    m = json.loads((SOURCE.parent / "effort-ranking.json").read_text())["current"]
    report = dict(
        sources=[PRIME95+"#L6171", PRIME95+"#L17338", PRIME95+"#L18212",
                 ECM+"rho.c#L46", ECM+"rho.c#L671", ECM+"README#L155"],
        assumptions="Poisson factor model, P-1 and new orders independent given factor size. "
                    "Costs in full tests with favorable perfect pairing proxy, no overheads.",
        gfn=scenario(gfn["tf_bits"], 2*candidate["L"], pm1["b1"], pm1["b2"], candidate["steps"]),
        mersenne=scenario(m["tf_bits"], 2*m["exponent"], m["b1"], m["b2"], m["exponent"]-19575))
    print(json.dumps(report, indent=2, allow_nan=False))
