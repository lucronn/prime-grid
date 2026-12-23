"""Exactly integrate one-bit predictions over screened GFN residue classes."""

from fractions import Fraction
from hashlib import sha256
from itertools import product
from math import ceil, log, log1p, prod

import numpy as np

from gfn_class_screen import GOAL
from gfn_doubled_order import LIVE
from gfn_dyadic_panel import RATE, binomials


# Regenerate with gfn_class_screen.policy on the verified 40-bit census.
SIZES = (
    2, 28, 177, 624, 1682, 3595, 6665, 10133, 13543, 16098, 16954, 16494, 14579,
    12356, 10176, 8611, 7197, 6539, 6690, 6856, 6764, 6738, 6460, 6049, 5583, 5237,
    4757, 4368, 4161, 3812, 3636, 3401, 3281, 3001, 2644, 2451, 2316, 2058, 1867,
    1792, 1728, 1529, 1464, 1354, 1211, 1181, 1121, 1018, 946, 881, 775, 734,
    651, 599, 563, 524, 478, 493, 410, 401, 365, 360, 306, 301, 287,
    253, 216, 229, 196, 184, 161, 162, 135, 113, 143, 120, 97, 94,
    79, 86, 59, 71, 54, 49, 53, 53, 34, 38, 45, 39, 29,
    28, 26, 22, 29, 19, 14, 16, 10, 17, 11, 17, 9, 7,
    9, 7, 6, 2, 10, 5, 3, 4, 1, 2, 3, 2, 6,
    1, 2, 0, 0, 1, 0, 2, 1, 0, 1, 0, 0,
)
SURVIVAL = {45: .888679869341, 46: .869381314136}


def frequencies():
    sizes = np.zeros(506, dtype="<u8")
    sizes[:len(SIZES)] = SIZES
    sizes[[460, 497, 500, 505]] = 1
    assert sha256(sizes.tobytes()).hexdigest() == (
        "05a486cacf2353b7e52474f641d71987093573b9b5e7dbc15ad55f2e94ac400f")
    selected = np.flatnonzero(sizes[1:])+1
    counts = sizes[selected].astype(np.int64)
    assert counts.sum() == 262142 and selected @ counts == 5197025
    return selected, counts


def model(sizes, counts, budgets, p0, survival):
    """Return P(occupied) and unconditional P(hit if selected) per size."""
    unique, positions = np.unique(sizes, return_inverse=True)
    grouped = binomials(unique, survival)[positions]
    draws = np.minimum(budgets[:, None], np.arange(sizes[-1]+1))
    occupied = -np.expm1(sizes*log1p(-p0))
    hits = (grouped*-np.expm1(draws*log1p(-p0/survival))).sum(axis=1)
    assert np.all(hits <= occupied+1e-14)
    return counts, occupied, hits


def optimum(law, sensitivity, false):
    """Optimize the class choice conditional on all independent reports."""
    counts, occupied, hits = law
    assert 0 <= false <= sensitivity <= 1
    if sensitivity == false:
        return float(max(hits))
    reported = false+(sensitivity-false)*occupied
    positive = sensitivity*hits/reported
    fallback = max((1-sensitivity)*hits/(1-reported))
    order = positive.argsort()[::-1]
    log_none = counts[order]*np.log1p(-reported[order])
    first = np.exp(np.r_[0., np.cumsum(log_none[:-1])])*-np.expm1(log_none)
    return float(fallback+first @ np.maximum(0., positive[order]-fallback))


def controls():
    """Compute joint report and hit probabilities from the hidden three-state rows."""
    f = Fraction
    p, t = f(1, 8), f(3, 4)
    weights = 1-t, t-p, p
    checked = 0
    for sizes, quotas in (((1, 2, 3), (1, 2, 2)), ((2, 2, 4), (1, 1, 3))):
        law = model(np.array(sizes), np.ones(3), np.array(quotas), float(p), float(t))
        for r, error in ((1, 0), (1, f(1, 4)), (f(1, 2), 0), (f(3, 4), f(1, 8)),
                         (0, 0), (1, 1), (f(1, 3), f(1, 3))):
            tables = []
            for h, k in zip(sizes, quotas, strict=True):
                flags = [[f(0), f(0)] for _ in range(2)]
                for states in product(range(3), repeat=h):
                    mass = prod(weights[x] for x in states)
                    flag = r if 2 in states else error
                    # The fixed order lists survivors in the original order.
                    hit = 2 in [x for x in states if x][:k]
                    for i, chance in enumerate((1-flag, flag)):
                        flags[i][0] += mass*chance
                        flags[i][1] += mass*chance*hit
                tables.append(flags)
            exact = f(0)
            for pattern in product(*tables):
                exact += max(prod(pair[int(i == j)] for i, pair in enumerate(pattern))
                             for j in range(len(pattern)))
                checked += 1
            assert abs(float(exact)-optimum(law, float(r), float(error))) < 1e-13
    print("Exhaustive bit patterns and choices", checked)


def boundary(law, *, sensitivity=None):
    """Return the passing side of a bracket, to well below the displayed resolution."""
    def score(x):
        if sensitivity is None:
            return optimum(law, x, 0.)
        return optimum(law, sensitivity, x)

    if sensitivity is None:
        fail, passed = 0., 1.
    else:
        fail, passed = sensitivity, 0.
    if score(passed) < GOAL:
        return None
    assert score(fail) < GOAL
    for _ in range(60):
        middle = (fail+passed)/2
        if score(middle) < GOAL:
            fail = middle
        else:
            passed = middle
    assert score(fail) < GOAL <= score(passed)
    return passed


def main():
    controls()
    sizes, counts = frequencies()
    budgets = np.where(sizes == 460, 14, 15)
    print("Seconds per class using all slack", 44627.75862189/counts.sum())
    for depth, survival in SURVIVAL.items():
        for density in (1., .99):
            p0 = RATE*32*density*LIVE/(sizes @ counts)
            law = model(sizes, counts, budgets, p0, survival)
            ideal = optimum(law, 1., 0.)
            # Independent smallest-positive-class calculation at a common 15 jobs.
            uniform = model(sizes, counts, np.full(len(sizes), 15), p0, survival)
            full = optimum(uniform, 1., 0.)
            assert ideal <= full+1e-14 and full-ideal <= p0/survival
            nominal = {(45, 1.): .507812433105, (45, .99): .504505577362,
                       (46, 1.): .512747356459, (46, .99): .509420380951}
            assert abs(full-nominal[depth, density]) < 2e-12
            r = boundary(law)
            print("Depth, density, random best, perfect, sensitivity, positive controls",
                  depth, density, optimum(law, .5, .5), ideal, r, ceil(log(.05)/log(r)))
            for sensitivity in (1., .99):
                f = boundary(law, sensitivity=sensitivity)
                print("Sensitivity, at no false flags, at 1 ppm, maximum f, negative controls",
                      sensitivity, optimum(law, sensitivity, 0.), optimum(law, sensitivity, 1e-6),
                      f, None if f is None else ceil(log(.05)/log1p(-f)))
            # With common noise, all negatives flip together. On that event the
            # policy takes a tied, singleton class in the all-positive report.
            coupled = (1-1e-6)*ideal+1e-6*p0
            assert coupled > GOAL > optimum(law, 1., 1e-6)
            print("Common false flags at 1 ppm, adequate fraction", coupled, GOAL/ideal)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable exact policy comparisons")
    main()
