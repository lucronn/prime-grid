"""How much probability can even a perfect choice of grid period concentrate?"""

import resource
from hashlib import sha256
from math import expm1, fsum, log
from time import process_time

import numpy as np

from grid_census import LIMIT
from grid_inspector_mersenne_budget import candidate_probabilities

WIDTH = 32767
K = 14


def partitions(p):
    for q in (24, 2310, 30030, 32766, 32767, 32768, 60060, 65535, 65536, 131072):
        yield f"period-{q}", p % q
    for bit in range(1, 15):
        yield f"bits-{bit}", (p >> bit) & 32767
    row, column = np.divmod(p - 1 + WIDTH // 2, WIDTH)
    column -= WIDTH // 2
    assert (row * WIDTH + column == p - 1).all()
    yield "folded-column", abs(column)
    yield "row", row
    yield "down", abs(column - row)
    yield "up", abs(column + row)


def assess(name, group, hazard, threshold):
    """The input order is already descending by per-label hazard."""
    counts = np.bincount(group)
    labels = np.flatnonzero(counts)
    sizes = counts[labels]
    start = sizes.cumsum() - sizes
    ordered = hazard[np.argsort(group, kind="stable")]
    mass = np.add.reduceat(ordered, start)
    selected = np.zeros_like(mass)
    for i in range(K):
        active = sizes > i
        selected[active] += ordered[start[active] + i]
        if i == 8:
            nine = selected / mass

    share = selected / mass
    top = int(share.argmax())
    block = hazard[group == labels[top]]
    assert abs(share[top] - fsum(block[:K]) / fsum(block)) < 1e-12
    feasible = share >= threshold
    assert (sizes[feasible] <= 16).all()
    assert (sizes[nine >= threshold] <= 10).all()
    print(
        name,
        len(labels),
        sizes.min(),
        int(labels[top]),
        sizes[top],
        round(nine.max(), 8),
        round(share[top], 8),
        round(-expm1(-share[top] * log(2) / threshold), 8),
        int(feasible.sum()),
        sizes[feasible].sum(),
        int((nine >= threshold).sum()),
    )
    return float(share.max())


def main():
    first = process_time()
    labels, depth, probability = candidate_probabilities()
    assert sha256(labels.astype("<u4").tobytes()).hexdigest() == (
        "0f68d893a65f7b933541a3813b79eddeae8cccf50ed7b0d2b8dac13496b104cc"
    )
    n = int(labels.searchsorted(LIMIT))
    assert n == 2328329
    hazard = -np.log1p(-probability[:n])
    order = np.argsort(-hazard)
    p = labels[order].astype(np.int32)
    hazard = hazard[order]
    del labels, depth, probability, order
    H = fsum(hazard)
    target = log(2) / H
    ratio = hazard[0] / hazard[-1]
    expectation = fsum(-np.expm1(-hazard))
    multiplicative = -np.expm1(-hazard[0]) / -np.expm1(-hazard[-1])
    print("Total, target, ratio, expected count", H, target, ratio, expectation)
    assert ratio < 1.552 and multiplicative < 1.552
    for k, independent, general in ((9, 11, 17), (14, 17, 27)):
        for limit, threshold in ((independent, target), (general, 0.5 / expectation)):
            cap = k * 1.552 / (k * 1.552 + limit - k)
            assert cap < threshold
            print(k, limit, cap, threshold)
    print(
        "Name, groups, minimum, best ID, size, share9, share14, chance14, feasible groups, members, feasible9"
    )
    shares = {
        name: assess(name, group, hazard, target) for name, group in partitions(p)
    }
    assert shares["period-32767"] < 0.287123 and shares["period-2310"] < 0.004225
    assert shares["bits-11"] < 0.875001 and shares["row"] >= target
    for span in (10, 11):
        best = max(shares["bits-" + str(j)] for j in range(1, span + 1))
        print(
            "Bits through offset, best share, required within-group contrast",
            span,
            best,
            target * (1 - best) / ((1 - target) * best),
        )
    print(
        "CPU, peak bytes",
        process_time() - first,
        resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
    )


if __name__ == "__main__":
    main()
