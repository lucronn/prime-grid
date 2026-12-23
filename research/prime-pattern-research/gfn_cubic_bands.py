"""Freeze cross-band cubic-class rankings and measure all subsequent hits."""

from dataclasses import dataclass
from hashlib import sha256
from math import lcm, prod
from time import process_time

import numpy as np
from gmpy2 import powmod

from gfn_quadratic_panel import select
from structure import primes_through


SIZE = 96
DRAWS = 4095
COUNT_HASHES = {
    2: ("0f1114229d7e3ba281e57be924ecbe43490288bff5d3bf2295bd1711c7c17d09",
        "d02e6bbd98b99052c55841e106ec00eb3bb0a0399c5703300bf126bc0b3e9e00"),
    3: ("4425ed1e797ac9b07c4cae14251a6ca9c8d9ceca23717d8822a657dae6a11c63",
        "e1087fc51098b230484186245126d853c83c65fef2880394b4bf3f46d790c62e"),
}


@dataclass
class Panel:
    j: int
    s: int
    columns: list
    rows: list
    cores: np.ndarray
    early: np.ndarray
    chosen: np.ndarray
    ties: np.ndarray
    random: np.ndarray
    rng: np.random.Generator


def moduli(j, begin, end):
    step = 2 << j
    return [q for q in primes_through(step*end)
            if q >= step*begin+1 and (q-1) % step == 0]


def primary(q, j):
    k = (q-1) >> (j+1)
    return k % 3 == 0 and (j != 2 or k % 2 == 1)


def rank(j, s, columns, positions, ties):
    """Order columns by the exact common-period survival numerator."""
    length = 1 << j
    assert positions and all(primary(q, j) for q in positions)
    assert max(positions) < min(columns)
    weights = []
    for c in columns:
        a = c << s
        value = prod(q - 3*length if pow(a, (q-1)//3, q) == 1 else q
                     for q in positions)
        weights.append(value)
    order = sorted(range(SIZE), key=lambda i: (-weights[i], ties[i]))
    selected = np.zeros(SIZE, dtype=bool)
    selected[order[:32]] = True
    print("Score primes, distinct products, tie at cutoff", len(positions),
          len(set(weights)), weights[order[31]] == weights[order[32]])
    return selected


def prepare(j, s, start_c, start_t):
    clock = process_time()
    columns = [c for c in primes_through(start_c+3000) if c >= start_c][:SIZE]
    rows = [start_t+6*i+d for i in range(SIZE//2) for d in (0, 2)]
    cores = np.outer(np.array(rows, dtype=np.int64)**3, columns)
    assert np.unique(cores).size == SIZE**2 and cores.max() < 1 << s
    assert max(rows) < min(columns) and np.all(np.isin(cores % 6, (1, 5)))
    rng = np.random.Generator(np.random.PCG64(202612210539+j))
    ties = rng.random(SIZE)
    random = rng.random(cores.shape)
    print("Panel, c, t, D range, generation CPU", j, (columns[0], columns[-1]),
          (rows[0], rows[-1]), (int(cores.min()), int(cores.max())), process_time()-clock)

    clock = process_time()
    primes = moduli(j, 1, 128)
    early = np.ones(cores.shape, dtype=bool)
    for q in primes:
        residue = (cores % q)*pow(2, s, q) % q
        for _ in range(j):
            residue = residue**2 % q
        early &= residue != q-1
    assert early.sum(axis=1).min() > 0
    print("Early primes, survivors, CPU", len(primes), early.sum(), process_time()-clock)
    clock = process_time()
    score_primes = [q for q in primes if q > 12*(2 << j) and primary(q, j)]
    chosen = rank(j, s, columns, score_primes, ties)
    selected = chosen & early
    digest = sha256(selected.tobytes()).hexdigest()
    assert digest == {
        2: "d6faf7656b941b1bae591f0f9d35d40a42f865a6847c517b79a21b7ddf0bf82e",
        3: "6571fe866a05059f0ff4eabfa1a3728485228ea7e8e7c979ccff1de234d83d5a",
    }[j]
    print("Quota, mask digest, scoring CPU", selected.sum(), digest, process_time()-clock)
    return Panel(j, s, columns, rows, cores, early, chosen, ties, random, rng)


def census(panel):
    """Join the two axes, verifying every hit and its full multiplicity."""
    clock = process_time()
    length = 1 << panel.j
    counts = np.zeros(panel.cores.shape, dtype=np.int32)
    total = np.zeros_like(counts)
    positions = moduli(panel.j, 128, 2048)
    special = [q for q in positions if primary(q, panel.j)]
    matches = 0
    for q in positions:
        row_table = {}
        for row, t in enumerate(panel.rows):
            row_table.setdefault(pow(t, 3*length, q), []).append(row)
        for col, c in enumerate(panel.columns):
            target = -pow(c << panel.s, -length, q) % q
            for row in row_table.get(target, ()):
                if not panel.early[row, col]:
                    continue
                matches += 1
                base = int(panel.cores[row, col]) << panel.s
                n = base**length+1
                assert n % q == 0
                multiplicity = 0
                while n % q == 0:
                    multiplicity += 1
                    n //= q
                total[row, col] += multiplicity
                if primary(q, panel.j):
                    counts[row, col] += multiplicity
    print("Late q, primary q, distinct matches, CPU", len(positions), len(special),
          matches, process_time()-clock)
    for name, cell, expected in zip(("primary", "all"), (counts, total),
                                    COUNT_HASHES[panel.j], strict=True):
        assert cell.max() < 256
        digest = sha256(cell.astype("u1").tobytes()).hexdigest()
        assert digest == expected
        print(name, "histogram, sum, digest", np.bincount(cell[panel.early]), cell.sum(), digest)
    clock = process_time()
    diagnostic = rank(panel.j, panel.s, panel.columns, special, panel.ties)
    print("In-band ranking CPU", process_time()-clock)
    return counts, total, diagnostic


def measured(values, pool, selected):
    observed = int(values[selected].sum())
    expected = float(np.sum(values.sum(axis=1)*selected.sum(axis=1)/pool.sum(axis=1)))
    return observed, expected, observed/expected


def uncertainty(panel, counts):
    """Exchange whole score columns. Resample both axes with the scoring rule fixed."""
    pool = panel.early
    rng = panel.rng
    hits = counts.sum(axis=0)
    sizes = pool.sum(axis=1).tolist()
    denominator = lcm(*sizes)
    scaled = [int(x)*(denominator//size) for x, size in zip(counts.sum(axis=1), sizes, strict=True)]
    means = np.array(scaled, dtype=object) @ pool
    observed = int(hits[panel.chosen].sum())
    expected = means[panel.chosen].sum()
    lower = 0
    for _ in range(DRAWS):
        indices = rng.permutation(SIZE)[:32]
        if int(hits[indices].sum())*expected <= observed*means[indices].sum():
            lower += 1
    p_value = (lower+1)/(DRAWS+1)
    probs = np.full(SIZE, 1/SIZE)
    rows = rng.multinomial(SIZE, probs, size=DRAWS)
    ratios = []
    for start in range(0, DRAWS, 128):
        row_weights = rows[start:start+128]
        cols = rng.multinomial(SIZE, probs, size=len(row_weights))
        sizes = cols @ pool.T
        quotas = (cols*panel.chosen) @ pool.T
        rates = np.divide(quotas, sizes, out=np.zeros_like(sizes, dtype=float), where=sizes > 0)
        reference = np.sum(row_weights*rates*(cols @ counts.T), axis=1)
        actual = np.sum(row_weights*((cols*panel.chosen) @ counts.T), axis=1)
        assert np.all(reference > 0)
        ratios.extend(actual/reference)
    interval = np.quantile(ratios, (.025, .975))
    print("Permutation count, p, bootstrap", lower, p_value, interval)
    return p_value, interval


def label(panel, deep, arms):
    clock = process_time()
    labels = np.zeros_like(panel.early)
    duration = np.zeros(panel.cores.shape)
    replay = 0.0
    for row, col in zip(*np.where(panel.early), strict=True):
        start = process_time()
        n = (int(panel.cores[row, col]) << panel.s)**(1 << panel.j)+1
        assert n % 12 == 5
        if powmod(3, n//2, n) == n-1:
            labels[row, col] = True
            check = process_time()
            assert pow(3, n//2, n) == n-1
            replay += process_time()-check
        duration[row, col] = process_time()-start
    assert not (labels & ~deep).any()
    digest = sha256(labels.tobytes()).hexdigest()
    assert digest == {
        2: "4a373ecd171a149eeda0070d38932306c3256196f1f31a7bcc73386c09f522f3",
        3: "13f6abffa157cb345ca9ebfee5c486e74dddb67bee02022cf5dbd670f9d673b8",
    }[panel.j]
    print("Primes, total label CPU, positive replays, digest", labels.sum(),
          process_time()-clock, replay, digest)
    for name, arm in arms.items():
        print(name, "quota, primes, selected CPU", arm.sum(), labels[arm].sum(), duration[arm].sum())
    print("Prime observation, expectation, lift", measured(labels, panel.early, arms["early score"]))


def evaluate(panel):
    print("Held-out panel", panel.j)
    counts, total, diagnostic = census(panel)
    early = panel.early
    deep = early & (total == 0)
    selected = early & panel.chosen
    for name, arm in (("in-band", early & diagnostic), ("early score", selected)):
        print(name, "quota", arm.sum(), "primary", measured(counts, early, arm),
              "all", measured(total, early, arm), "survival", measured(deep, early, arm))
    ratio = measured(counts, early, selected)[2]
    p_value, interval = uncertainty(panel, counts)
    passed = (ratio <= .90 and p_value < .025 and interval[1] < 1
              and measured(deep, early, selected)[2] >= 1.03)
    print("Transfer", passed)
    clock = process_time()
    quotas = selected.sum(axis=1)
    flat = np.zeros(SIZE)
    random = select(early, quotas, panel.random, flat)
    deep_random = select(deep, np.minimum(quotas, deep.sum(axis=1)), panel.random, flat)
    print("Random controls CPU and deep shortfall", process_time()-clock, quotas.sum()-deep_random.sum())
    print("Early random primary, all, survivors", counts[random].sum(), total[random].sum(),
          deep[random].sum())
    label(panel, deep, {"early score": selected, "random": random, "deep": deep_random})


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable cohort and arithmetic checks")
    panels = [prepare(2, 41, 20011, 5), prepare(3, 45, 80021, 293)]
    assert panels[0].cores.max() < panels[1].cores.min()
    for frozen in panels:
        evaluate(frozen)
