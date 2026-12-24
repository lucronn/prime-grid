"""Check a center-blind 13 × 13 score against certified reduced fourth powers."""

from argparse import ArgumentParser
from dataclasses import dataclass
from hashlib import sha256
from pathlib import Path
from resource import RUSAGE_CHILDREN, getrusage
from time import process_time

import numpy as np

from gfn_family_four_lines import random_control, summary, training
from gfn_family_four_square_lines import checked_counts, strata
from gfn_family_four_yield import FROZEN, REFERENCE, SAMPLES, load, screen
from prime_thirteen_four_rank import PROVED, euler


TILE = 128
SEED = 20261223970
SQUARE_SELECTIONS = {
    (2, 12): "e2da554bae64d16b3f5efc24d12a7bbb8cc0597998a9cc6cee70b682e0fb937b",
    (2, 14): "d0160c0d39df493c6dd125b38b318de3e6a1dcb19e29fde2adeabda21298ce4f",
    (4, 12): "686f63c782dd010d8b3907ea38b4f292b9a84d69a4c78cdd5a05842618c70d8e",
    (4, 14): "29e830450cf2eacffd381e39645bd647ac4e662ea7f44ea04def3686a437324c",
}


def cpu():
    children = getrusage(RUSAGE_CHILDREN)
    return process_time() + children.ru_utime + children.ru_stime


def neighbor_scores(board, row, col):
    _, present = checked_counts(board > 0, row, col)
    _, survived = checked_counts(board == 2, row, col)
    assert np.all(present >= survived)
    probability = 4_542_689 / 5_051_947
    score = (survived - probability * present) / np.sqrt(np.maximum(1, present))
    return np.rint(score * 1e6).astype(np.int32)


@dataclass
class Pool:
    z: np.ndarray
    group: np.ndarray
    tile: np.ndarray
    picks: dict
    selection_cpu: dict
    setup_cpu: float
    seed: int


def freeze(n, depth, z, tile, score, deep=None):
    start = cpu()
    seed = SEED + 100*n + depth
    rng = np.random.default_rng(seed)
    _, group = np.unique(strata(z), return_inverse=True)
    sizes = np.bincount(group)
    quotas = sizes // 2
    parts = np.split(np.argsort(group, kind="stable"), sizes.cumsum()[:-1])
    for part in parts:
        rng.shuffle(part)
    setup_cpu = cpu() - start
    print("Power, depth, eligible, strata, slots, setup CPU",
          n, depth, len(z), len(sizes), quotas.sum(), setup_cpu)
    picks = {}
    times = {}
    rules = {"uniform": None, "square": -score}
    if deep is not None:
        rules["direct"] = ~deep
    for name, key in rules.items():
        start = cpu()
        mask = np.zeros(len(z), dtype=bool)
        for part, quota in zip(parts, quotas, strict=True):
            order = part if key is None else part[np.argsort(key[part], kind="stable")]
            mask[order[:quota]] = True
        times[name] = cpu() - start
        assert np.array_equal(np.bincount(group[mask], minlength=len(sizes)), quotas)
        picks[name] = mask
        print(name, "selection CPU, selected z SHA-256", times[name], sha256(z[mask]).hexdigest())
    if deep is not None:
        available = np.bincount(group[deep], minlength=len(sizes))
        shortfall = np.maximum(quotas - available, 0).sum()
        assert (picks["direct"] & ~deep).sum() == shortfall
        print("Direct shortfall", shortfall)
    return Pool(z, group, tile, picks, times, setup_cpu, seed)


def prepare(n, rows, board, positions, live):
    start = cpu()
    panels = screen(rows, n)
    assert [sha256(x).hexdigest() for x in panels.values()] == FROZEN[n]
    z, deep = panels[12], panels[14]
    index = live.searchsorted(z)
    assert np.array_equal(live[index], z)
    row, col = np.divmod(positions[index], len(board))
    assert np.all(board[row, col] == 2)
    inside = (row >= 6) & (col >= 6) & (row < len(board)-6) & (col < len(board)-6)
    kept = np.zeros(len(z), dtype=bool)
    kept[z.searchsorted(deep)] = True
    assert np.array_equal(z[kept], deep)
    print("Power, depth-12 and depth-14 edge exclusions", n, (~inside).sum(), (kept & ~inside).sum())
    z, row, col, kept = z[inside], row[inside], col[inside], kept[inside]
    tile = (row // TILE) * ((len(board) + TILE - 1) // TILE) + col // TILE
    setup = cpu() - start
    start = cpu()
    score = neighbor_scores(board, row, col)
    feature = cpu() - start
    print("Power, reduced screens and mapping CPU, feature CPU, score SHA-256",
          n, setup, feature, sha256(score).hexdigest())
    shallow = freeze(n, 12, z, tile, score, kept)
    primary = freeze(n, 14, z[kept], tile[kept], score[kept])
    for depth, pool in ((12, shallow), (14, primary)):
        selected = pool.z[pool.picks["square"]]
        assert sha256(selected).hexdigest() == SQUARE_SELECTIONS[n, depth]
    return deep, shallow, primary, setup, feature


def compare(pool, positives):
    start = cpu()
    hit = np.isin(pool.z, positives, assume_unique=True)
    sizes = np.bincount(pool.group)
    counts = np.bincount(pool.group[hit], minlength=len(sizes))
    quotas = sizes // 2
    tiles, region = np.unique(pool.tile, return_inverse=True)
    draws, sample = random_control(sizes, counts, quotas, len(tiles), pool.seed + 10_000)
    expected = hit * (quotas / sizes)[pool.group]
    assert np.isclose(expected.sum(), (quotas * counts / sizes).sum())
    print("Tiles, primes, excluded edge primes, matched mean",
          len(tiles), hit.sum(), len(positives) - hit.sum(), expected.sum())
    print("Rule, hits, misses, recall, prime fraction, ratio, tile interval, upper p")
    for name, mask in pool.picks.items():
        selected = mask & hit
        found = selected.sum()
        result = summary(region, sample, selected, expected, draws >= found)
        print(name, found, hit.sum()-found, found/hit.sum(), found/mask.sum(), *result)
        if name == "square":
            ratio, low, _, tail = result
            advance = ratio > 1 and low > 1 and tail < .025
    print("Statistics CPU", cpu() - start)
    return hit, advance


def evaluate(n, deep, shallow, primary, setup, feature, load_cpu, board_cpu):
    start = cpu()
    positives = np.fromiter((z for z in memoryview(deep) if euler(z, n)), dtype="<u8")
    assert sha256(positives).hexdigest() == PROVED[n]
    recovery = cpu() - start
    print("Power, full deep pool, certified primes, recovery CPU", n, len(deep), len(positives), recovery)
    print("Diagnostic depth 12")
    early, _ = compare(shallow, positives)
    print("Primary depth 14")
    hit, advance = compare(primary, positives)
    assert np.array_equal(primary.z[hit], shallow.z[early])
    prices = {}
    for name, mask in primary.picks.items():
        total = load_cpu + setup + primary.setup_cpu + primary.selection_cpu[name]
        if name == "square":
            total += board_cpu + feature
        total += recovery * mask.sum() / len(deep)
        prices[name] = total / (hit & mask).sum()
        print(name, "projected CPU and ms per recovered prime", total, 1e3*prices[name])
    print("Modeled speedup, fraction saved, meets primary thresholds",
          prices["uniform"]/prices["square"], 1-prices["square"]/prices["uniform"], bool(advance))
    return advance


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("live", type=Path, help="Archived 40-bit sorted survivor list")
    parser.add_argument("--labels", action="store_true", help="Recover both archived prime lists")
    args = parser.parse_args()
    start = cpu()
    board, positions, live = training()
    assert len(live) == 4_542_689 and np.count_nonzero(board) == 5_051_947
    board_cpu = cpu() - start
    start = cpu()
    source = load(args.live, "<u8", REFERENCE[40][2])
    load_cpu = cpu() - start
    print("Board and input CPU", board_cpu, load_cpu)
    panels = {n: prepare(n, source[::step], board, positions, live) for n, step in SAMPLES.items()}
    print("Both panels frozen", flush=True)
    if args.labels:
        outcomes = [evaluate(n, *panel, load_cpu, board_cpu) for n, panel in panels.items()]
        print("Advance to fresh data", all(outcomes))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    main()
