"""Cost target for using the Mersenne total parity as an exact rejection screen."""

import resource
from hashlib import sha256
from math import expm1, fsum, log

import numpy as np

from grid_inspector_effort import (
    DATA,
    GAMMA,
    PLAN,
    YEAR,
    candidates,
    checked_ms,
    pm1_model,
)


def candidate_probabilities():
    labels, depths, pm = candidates()
    denominator = labels.astype(np.float64)
    survival = pm1_model(DATA / "pm1prob.c")
    for p, effort in pm.items():
        i = labels.searchsorted(p)
        assert labels[i] == p and depths[i] == effort[0]
        denominator[i] *= survival(p, *effort)
    probability = (depths - 1) / (GAMMA * denominator)
    return labels, depths, probability


def select():
    labels, depths, probability = candidate_probabilities()
    order = np.argsort(-probability)
    hazard = -np.log1p(-probability[order])
    crossing = int(np.cumsum(hazard).searchsorted(log(2)))
    before = fsum(hazard[:crossing])
    after = before + hazard[crossing]
    assert before < log(2) < after
    threshold = probability[order[crossing]]
    assert np.count_nonzero(probability >= threshold) == crossing + 1
    assert threshold > max(76 / 450_000_000, 81 / 480_000_000) / GAMMA
    chosen = np.sort(order[: crossing + 1])[::-1]
    assert chosen[-1] == 0
    picked = labels[chosen]
    assert (np.diff(picked) < 0).all()
    print(
        "Selection and boundary",
        len(chosen),
        picked[0],
        picked[-1],
        labels[order[crossing]],
    )
    print("Before, after, cutoff", -expm1(-before), -expm1(-after), threshold)
    print("Digest", sha256(picked.astype("<u4").tobytes()).hexdigest())
    print("Measured-plan labels", int((picked <= PLAN).sum()))
    return picked, depths[chosen], -expm1(-after)


def lift_bound(labels, depths, probability):
    assert depths.min() == 76
    d = depths.astype(np.float64)
    bound = float(np.ldexp(labels / d, -depths).sum())
    coarse = int(labels.sum()) / (76 * 2**76)
    assert bound <= coarse
    assert probability - 900 * bound > 0.5
    print(
        "Lift budget, uniform 76-bit budget, allowed multiplier",
        bound,
        coarse,
        (probability - 0.5) / bound,
    )
    print("Lower at lifts 1, 900", probability - bound, probability - 900 * bound)


def deadlines(labels):
    step = checked_ms()["checked_ms"] / 1000
    # Charge p steps per independent confirmation. Include both in each deadline.
    n = len(labels)
    indices = np.arange(1, n + 1)
    for repeat in (2, 3, 4):
        allowed = (YEAR - (repeat * step) * labels) / indices
        common = (YEAR - repeat * step * labels[0]) / n
        print(
            "Pass equivalents, binding position, seconds, fixed reserve",
            repeat,
            allowed.argmin() + 1,
            allowed.min(),
            common,
        )
        if repeat == 2:
            assert allowed.argmin() == n - 1
            assert abs(allowed.min() - (YEAR - 2 * step * labels[-1]) / n) < 1e-12
            assert np.all(13.28 * indices + 2 * step * labels < YEAR - 86400)
            print(
                "Remaining seconds at 13.28",
                float((YEAR - 13.28 * indices - 2 * step * labels).min()),
            )
    for scaled in (1.0, 1.5, 2.0):
        factor = np.maximum(1, labels / PLAN) ** scaled
        allowed = (YEAR - 2 * step * labels * factor) / indices
        print(
            "Power scaling above measured plan",
            scaled,
            allowed.min(),
            labels[allowed.argmin()],
        )


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (12, 13))
    labels, depths, chance = select()
    lift_bound(labels, depths, chance)
    deadlines(labels)
