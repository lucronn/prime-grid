"""Compare runs of 13 sorted survivors with previously certified prime labels."""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from time import process_time

import numpy as np

from gfn_family_four_gaps import RADIUS, scalar
from gfn_family_four_lines import random_control, summary
from gfn_family_four_square_lines import strata
from gfn_family_four_yield import FROZEN, REFERENCE, SAMPLES, load, screen
from prime_thirteen_four_rank import PROVED, euler


def gap_scores(deep):
    start = process_time()
    z = deep.astype(np.int64)
    assert RADIUS == 6 and np.all(z[:-1] < z[1:]) and 0 < z[0] < z[-1] < 1 << 40
    span = z[12:] - z[:-12]
    span_time = process_time() - start
    start = process_time()
    center = z[6:-6]
    mismatch = np.zeros_like(span)
    for k in range(1, 7):
        left = z[6-k:len(z)-6-k]
        right = z[6+k:len(z)-6+k]
        mismatch += np.abs(left + right - 2*center)
    # Each discrepancy is at most the span. Check int64 capacity before scaling.
    assert span.max() < (1 << 62) // 12_000_001
    mirror = (2_000_000*mismatch + span) // (2*span)
    mirror_time = span_time + process_time() - start
    for i in [*range(0, len(span), 1024), len(span)-1]:
        window = z[i:i+13].tolist()
        _, width, ratio, _ = scalar(window)
        radii = sum(abs(value-window[6]) for value in window)
        exact = 1_000_000*ratio*radii/width
        assert span[i] == width and mirror[i] == (exact.numerator + exact.denominator//2)//exact.denominator
    return {"uniform": None, "span": span, "mirror": mirror}, {
        "uniform": 0.0, "span": span_time, "mirror": mirror_time,
    }


def reduced_panel(seeds, n):
    panels = screen(seeds, n)
    assert [sha256(rows).hexdigest() for rows in panels.values()] == FROZEN[n]
    return panels[14]


def recover(deep, n):
    primes = np.fromiter((x for x in memoryview(deep) if euler(x, n)), dtype="<u8")
    assert sha256(primes).hexdigest() == PROVED[n]
    return primes


def half_groups(z, seed):
    _, group = np.unique(strata(z), return_inverse=True)
    sizes = np.bincount(group)
    parts = np.split(np.argsort(group, kind="stable"), sizes.cumsum()[:-1])
    rng = np.random.default_rng(seed)
    for part in parts:
        rng.shuffle(part)
    return group, parts, sizes // 2


def select_half(parts, quotas, group, key=None):
    mask = np.zeros(len(group), dtype=bool)
    for part, quota in zip(parts, quotas, strict=True):
        order = part if key is None else part[np.argsort(key[part], kind="stable")]
        mask[order[:quota]] = True
    assert np.array_equal(np.bincount(group[mask], minlength=len(quotas)), quotas)
    return mask


def prepare(n, seeds, load_time):
    start = process_time()
    deep = reduced_panel(seeds, n)
    z = deep[6:-6]
    group, parts, quotas = half_groups(z, 20261224010 + n)
    setup = load_time + process_time() - start
    print("Power, centers, strata, slots, common CPU", n, len(z), len(quotas), quotas.sum(), setup)
    scores, costs = gap_scores(deep)
    choices = {}
    for name, key in scores.items():
        start = process_time()
        mask = select_half(parts, quotas, group, key)
        costs[name] += process_time() - start
        choices[name] = mask
        print(name, "CPU, selection digest", costs[name], sha256(z[mask]).hexdigest())
    return deep, group, choices, costs, setup


def evaluate(n, deep, group, choices, costs, setup):
    start = process_time()
    primes = recover(deep, n)
    label_time = process_time() - start
    start = process_time()
    z = deep[6:-6]
    hit = np.isin(z, primes, assume_unique=True)
    sizes = np.bincount(group)
    counts = np.bincount(group[hit], minlength=len(sizes))
    quotas = sizes // 2
    expected = hit * (quotas / sizes)[group]
    assert np.isclose(expected.sum(), (counts*quotas/sizes).sum())
    region = np.arange(len(z)) // 4096
    draws, samples = random_control(sizes, counts, quotas, int(region[-1])+1, 20261224110+n)
    print("Power, recovery CPU, all primes, interior primes, matched mean",
          n, label_time, len(primes), hit.sum(), expected.sum())
    print("Rule, hits, misses, recall, yield, lift, limits, upper p, modeled CPU, ms/hit")
    advance = set()
    for name, mask in choices.items():
        selected = mask & hit
        found = selected.sum()
        ratio, low, high, tail = summary(region, samples, selected, expected, draws >= found)
        charge = setup + costs[name] + label_time * mask.sum() / len(deep)
        print(name, found, hit.sum()-found, found/hit.sum(), found/mask.sum(),
              ratio, low, high, tail, charge, 1000*charge/found)
        if name != "uniform" and ratio > 1 and low > 1 and tail < .0125:
            advance.add(name)
    print("Statistics CPU", process_time() - start)
    return advance


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("live", type=Path, help="Sorted 40-bit survivor file")
    parser.add_argument("--labels", action="store_true", help="Recover certified lists after selection")
    args = parser.parse_args()
    start = process_time()
    rows = load(args.live, "<u8", REFERENCE[40][2])
    load_time = process_time() - start
    panels = {n: prepare(n, rows[::step], load_time) for n, step in SAMPLES.items()}
    print("Both panels frozen", flush=True)
    if args.labels:
        results = [evaluate(n, *panel) for n, panel in panels.items()]
        print("Advance to fresh data", sorted(set.intersection(*results)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    main()
