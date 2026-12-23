"""Sensitivity check and an optimistic ceiling in the semismoothness model.

Grant all factors under 2^128 for free. For larger factors, ignore earlier
P-1 work entirely, allow both signs, credit six smooth bits and charge only
B1 squares even for ECM. Allow free stage two up to B2=2^40.

For a factor of x bits, y=log2(B1), and beta=log(B2)/log(B1), monotonicity
bounds rho(u) + integral_1^beta rho(u-v) dv/v by
    (1 + log(40/y)) rho((x-6-40)/y).
Integrate against dx/x for x >= 128. With a=(128-6-40)/y, the result is
at most (1+log(40/y)) y/128 int_a^infty rho(s) ds. The identity
    s rho(s) = integral_{s-1}^s rho(v) dv
implies rho(a+k) <= rho(a)/(a+1)^k for k=0,1,..., so that final integral is
at most (1+1/a) rho(a). A left Riemann sum with upward integer rounding
gives an upper estimate for rho(a), including its tail beyond the table.

The high-factor hazard of any collection of these curves is at most the sum
of their hazards. If this sum is bounded by r times cumulative cost at each
stopping point, survival to cost c is at least exp(-r*c) in the Poisson
model. Expected screening cost plus a final full test is therefore at least
integral_0^c exp(-r*t) dt + exp(-r*c), which is >= 1 for r <= 1.
This applies to the assumed smoothness model, not arbitrary primality tests.
"""
from math import exp, log, log2
import json

import numpy as np

from model import HERE, RACE, chance, estimate, repeats, survived


Z = 128
CREDIT = 6
B2_BITS = 40
PARTS = 4
GRID = 64
SCALE = 10**48


def upper_rho():
    table = [SCALE] * (GRID+1)
    rolling = GRID * SCALE
    for i in range(GRID+1, GRID*Z+1):
        value = (rolling + i - 1) // i
        table.append(value)
        rolling += value - table[i-GRID]
    return table


def upper_rate(steps):
    table = upper_rho()
    gap = Z - CREDIT - B2_BITS
    rates = []
    # Above 2^29, stage one alone costs more than one full test.
    assert steps < 2**29
    for j in range(PARTS+1, 29*PARTS+1):
        left = (j-1)/PARTS
        right = j/PARTS
        a = gap/right
        rho = table[gap*GRID*PARTS//j] / SCALE
        rate = (1 + log(B2_BITS/left)) * right/Z * (1 + 1/a) * rho
        cost = 2**left / steps
        rates.append(dict(y_interval=[left, right], rate=rate, cost=cost, ratio=rate/cost))
    worst = max(rates, key=lambda item: item["ratio"])
    assert worst["ratio"] < 1
    return worst


def calibration():
    # GMP-ECM README, Table 1, -power 1 column. Use half of 10^d as a
    # representative d-digit factor, before any thinning by previous P-1.
    rows = []
    for digits, b1, b2, curves in (
            (20, 11000, 1900000, 74), (25, 50000, 13000000, 221),
            (30, 250000, 130000000, 453), (35, 1000000, 1000000000, 984),
            (40, 3000000, 5700000000, 2541)):
        bits = np.array([digits*log2(10)-1])
        predicted = 1 / float(chance(bits, 3.134/log(2), b1, b2)[0])
        assert abs(predicted/curves-1) < 0.02
        rows.append(dict(digits=digits, b1=b1, b2=b2, published=curves, model=predicted))
    return rows


def analyze(data):
    tf = data["tf"]
    bits, weights = survived(tf, data["stride"], *data["pm1"])
    after_pm1 = exp(float(np.sum(weights[bits < Z])))
    return dict(free_screen_to_bits=Z, tf_speedup_ceiling=Z/tf,
                estimated_speedup_after_pm1=after_pm1, high_factor_worst=upper_rate(data["steps"]))


def repriced_ecm(data):
    """Keep the selected bounds and choose the curve count at revised prices."""
    selected = data["estimates"]["ECM"]["best_repeated"]
    bits, weights = survived(data["tf"], data["stride"], *data["pm1"])
    b1, b2 = selected["b1"], selected["b2"]
    row, first, both = estimate(bits, weights, data["steps"], "ECM", b1, b2)
    gcd = json.loads((RACE / "cofactor/yields.json").read_text())["gcd_seconds"]
    full = json.loads((RACE / "quartets/odds/next/comparison.json").read_text())["timing"]["full_days"]
    variants = {}
    for count in (0, 1, 2):
        prices = dict(stage_one_cost=25.55*b1/(2*data["steps"]) + count*gcd/(86400*full),
                      stage_two_cost=2*row["stage_two_cost"])
        variants[count] = repeats(weights, prices, first, both)
    return dict(b1=b1, b2=b2, stage_one_squares_per_b1=25.55/2,
                squares_per_pair=2, proxy_cpu_gcd_seconds=gcd, t4_full_days=full,
                by_charged_gcds_per_curve=variants)


if __name__ == "__main__":
    data = json.loads((HERE / "first.json").read_text())
    limits = dict(calibration=calibration(), credit_bits=CREDIT, free_b2_bits=B2_BITS,
                  stage_one_squares_per_b1=1, gfn=analyze(data["gfn"]),
                  mersenne=analyze(data["mersenne"]), gfn_sensitivity=repriced_ecm(data["gfn"]))
    print(json.dumps(limits, indent=2, allow_nan=False))
