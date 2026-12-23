"""Integrate all reveal orders for the first proposal of the frozen guided model."""

from itertools import permutations
from math import factorial, sqrt
from time import process_time

from proth_diffusion_fareyguide import (
    BITS, K, LIMIT, PERIODS, SPLITS, coordinates, ctx, eligible, fmpz,
    forms, np, prime_table, training,
)
from proth_diffusion_fareylearn import truth


def graph(width):
    """Ternary digit 2 means masked. Each edge fixes one digit to 0 or 1."""
    steps = 3**np.arange(width, dtype=np.int32)
    nodes = np.arange(3**width, dtype=np.int32)
    depth = np.zeros(len(nodes), dtype=np.uint8)
    masked = []
    for step in steps:
        missing = nodes[(nodes//step) % 3 == 2]
        masked.append(missing)
        depth[missing] += 1
    layers = [[] for _ in range(width+1)]
    for j, missing in enumerate(masked):
        remaining = depth[missing]
        for r in range(1, width+1):
            index = np.flatnonzero(remaining == r).astype(np.int32)
            layers[r].append((j, missing[index], index))
    return steps, layers


def signs(odds):
    """Preference at every partial state having the specified bit hidden."""
    width = odds.shape[1]
    changes = odds[1:].reshape(2, width, width)-odds[0]
    choices = []
    margin = float("inf")
    for j in range(width):
        score = np.array([odds[0, j]])
        for i in range(width):
            if i != j:
                score = np.concatenate((score+changes[0, i, j], score+changes[1, i, j], score))
        margin = min(margin, np.min(abs(score)))
        choices.append(np.sign(score).astype(np.int8))
    return choices, margin


def all_orders(indices, odds, edges):
    steps, layers = edges
    leaves = coordinates(indices)[:, :len(steps)] @ steps
    counts = np.zeros(3**len(steps), dtype=np.int32)
    counts[leaves] = 1
    for step in steps:
        view = counts.reshape(-1, 3, step)
        view[:, 2] = view[:, 0]+view[:, 1]
    assert counts[-1] == len(indices)
    choices, margin = signs(odds)
    mass = np.zeros(len(counts))
    mass[-1] = 1.
    for r in range(len(steps), 0, -1):
        for j, parent, index in layers[r]:
            left = parent-2*steps[j]
            right = parent-steps[j]
            preference = choices[j][index]
            x = counts[left]*np.where(preference < 0, 8, 1)
            y = counts[right]*np.where(preference > 0, 8, 1)
            common = mass[parent]/(r*np.maximum(x+y, 1))
            mass[left] += common*x
            mass[right] += common*y
    result = mass[leaves]
    assert np.all(result > 0) and abs(result.sum()-1) < 1e-12
    return result, margin


def control():
    """Explicitly enumerate all 120 orders for a small irregular support."""
    width = 5
    indices = np.array([1, 4, 5, 6, 9, 11, 13, 15, 18, 22, 28, 31])
    words = coordinates(indices)[:, :width]
    rng = np.random.default_rng(1726)
    edges = graph(width)
    odds = rng.normal(size=(1+2*width, width))
    total = np.zeros(len(indices))
    for order in permutations(range(width)):
        for i, bits in enumerate(words):
            alive = np.ones(len(indices), dtype=bool)
            weight = 1.
            exposed = []
            for j in order:
                score = odds[0, j]+sum(odds[1+k+width*bits[k], j]-odds[0, j] for k in exposed)
                weights = np.where(words[:, j] == (score > 0), 8, 1)*alive
                alive &= words[:, j] == bits[j]
                weight *= weights[alive].sum()/weights.sum()
                exposed.append(j)
            total[i] += weight
    checked, _ = all_orders(indices, odds, edges)
    flat, _ = all_orders(indices, np.zeros_like(odds), edges)
    assert np.max(abs(checked-total/factorial(width))) < 1e-14
    assert np.max(abs(flat-1/len(indices))) < 1e-14


def run():
    start = process_time()
    control()
    table = prime_table(LIMIT)
    rows = [row for row in forms(LIMIT) if table[row[0]] == row[0]]
    primorial = fmpz.primorial_ui(LIMIT)
    model, _ = training(rows, primorial)
    edges = graph(BITS)
    print("Orders, states, setup CPU", factorial(BITS), 3**BITS, process_time()-start)
    for name, exponents, offset in SPLITS:
        positive = expected = variance = integration = 0.
        margin = float("inf")
        for u in exponents:
            group = eligible(u, offset, rows, primorial)
            mask = truth(u, group)
            stamp = process_time()
            odds = sum(model[p, (2*u+1) % p] for p in PERIODS)/len(PERIODS)
            mass, gap = all_orders(group, odds, edges)
            integration += process_time()-stamp
            margin = min(margin, gap)
            positive += mass[mask].sum()
            n, count = len(group), int(mask.sum())
            expected += count/n
            variance += count*(n-count)/(n*(n-1))*np.sum((mass-1/n)**2)
        print(name, "sum first-draw probability, uniform, lift", positive, expected,
              positive/expected, flush=True)
        print("Permutation SD, standardized deviation, equivalent with replacement",
              sqrt(variance), (positive-expected)/sqrt(variance), K*positive)
        print("Minimum absolute score and integration CPU", margin, integration)
    print("Internal CPU", process_time()-start)


if __name__ == "__main__":
    ctx.threads = 1
    run()
