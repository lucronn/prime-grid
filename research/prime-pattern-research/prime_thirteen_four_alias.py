"""Compare 13-cell lines at every address of the same fourth-power product."""

from argparse import ArgumentParser
from hashlib import sha256
from fractions import Fraction
from math import ceil, sqrt
from pathlib import Path
from time import process_time

import numpy as np

import gfn_family_four_even_census_check as census
from gfn_family_four_axis import EVALUATION_TWO, split_panels
from gfn_family_four_even import axes, screen
from gfn_family_four_even_census import REFERENCE
from gfn_family_four_lines import DIRECTIONS, random_control, summary
from gfn_family_four_prune import addresses
from gfn_family_four_sign_temporal import direct_screen
from gfn_family_four_square_lines import strata
from gfn_family_four_transfer import member
from prime_thirteen_four_gaps import select_half
from prime_thirteen_four_rank import PROVED, euler


SEED = 20261224881
RADIUS = 6
RATE = 4_542_689 / 5_051_947


def grid():
    """Store one rank per address, with one extra rank for empty positions."""
    initial = screen()
    x, y = (np.array(list(axis), dtype="<u8") for axis in axes())
    ts = [t for t in census.progression() if 256 <= t < 4096]
    hits = census.direct(x, y, ts)
    assert sha256(hits).hexdigest() == REFERENCE[36][1]
    passed = np.ones(len(initial)+1, dtype=bool)
    passed[-1] = False
    passed[census.positions(hits, x, y, initial)] = False
    assert sha256(initial[passed[:-1]]).hexdigest() == REFERENCE[36][2]
    return initial, passed, addresses(x, y, initial)


def permute(board):
    """Shuffle the axes independently without changing full-window eligibility."""
    rng = np.random.default_rng(SEED)

    def order(size):
        indices = np.arange(size)
        edge = np.r_[0:RADIUS, size-RADIUS:size]
        indices[edge] = rng.permutation(edge)
        rng.shuffle(indices[RADIUS:-RADIUS])
        return indices

    return board[np.ix_(order(len(board)), order(len(board)))]


def neighborhood(board, cells, passed):
    """Gather at most 48 ranks per address and collapse all repeated neighbors."""
    side = len(board)
    offsets = np.array([(side*dr+dc)*k for dr, dc in DIRECTIONS.values()
                        for k in range(-RADIUS, RADIUS+1) if k], dtype=np.int32)
    flat = board.ravel()
    ranks = flat[cells[:, None]+offsets]
    ranks.sort(axis=1)
    keep = (ranks != len(passed)-1) & (ranks != flat[cells, None])
    keep[:, 1:] &= ranks[:, 1:] != ranks[:, :-1]
    b = np.count_nonzero(keep, axis=1)
    a = np.count_nonzero(keep & passed[ranks], axis=1)
    return a, b


def scalar(board, cell, passed):
    row, col = divmod(int(cell), len(board))
    neighbors = set()
    for i in range(-RADIUS, RADIUS+1):
        for j in range(-RADIUS, RADIUS+1):
            if i == 0 or j == 0 or abs(i) == abs(j):
                neighbors.add(int(board[row+i, col+j]))
    neighbors.discard(int(board[row, col]))
    neighbors.discard(len(passed)-1)
    return sum(bool(passed[i]) for i in neighbors), len(neighbors)


def controls():
    passed = np.array([True, True, False, True, False])
    board = np.full((13, 13), 4, dtype=np.int32)
    board[6, 6] = board[0, 12] = 0
    board[6, 0] = board[7, 7] = 1
    board[12, 6] = 2
    board[3, 4] = 3  # Outside all four lines.
    center = np.array([6*13+6])
    a, b = neighborhood(board, center, passed)
    assert (a[0], b[0]) == scalar(board, center[0], passed) == (1, 2)
    board[board != 0] = 4
    a, b = neighborhood(board, center, passed)
    assert (a[0], b[0]) == (0, 0)


def scores(board, ranks, copies, passed):
    """Group interior addresses by product, retaining row-major order within it."""
    wanted = np.zeros(len(passed), dtype=bool)
    wanted[ranks] = True
    cells = np.flatnonzero(wanted[board.ravel()]).astype(np.int32)
    keys = board.ravel()[cells]
    cells = cells[np.argsort(keys, kind="stable")]
    assert np.array_equal(board.ravel()[cells], np.repeat(ranks, copies))
    for coordinate in np.divmod(cells, len(board)):
        assert coordinate.min() >= RADIUS and coordinate.max() < len(board)-RADIUS

    values = np.empty(len(cells))
    for start in range(0, len(cells), 16384):
        batch = cells[start:start+16384]
        a, b = neighborhood(board, batch, passed)
        for i in range(0, len(batch), 1024):
            assert (a[i], b[i]) == scalar(board, batch[i], passed)
        values[start:start+len(batch)] = (a-RATE*b)/np.sqrt(np.maximum(1, b))

    ends = copies.cumsum()
    starts = ends-copies
    means = np.add.reduceat(values, starts)/copies
    for i in range(0, len(ranks), 2048):
        group = cells[starts[i]:ends[i]]
        assert np.all(group[1:] > group[:-1])
        counts = [scalar(board, cell, passed) for cell in group]
        expected = [(a-RATE*b)/sqrt(max(1, b)) for a, b in counts]
        assert np.allclose(values[starts[i]:ends[i]], expected, atol=1e-12, rtol=0)
        assert abs(means[i]-sum(expected)/len(expected)) < 1e-12
    return means, values[starts], values[ends-1]


def freeze(n, z, ranks, copies, board, shuffled, passed, digest):
    start = process_time()
    mean, first, last = scores(board, ranks, copies, passed)
    permuted = scores(shuffled, ranks, copies, passed)[0]
    labels, group = np.unique(10*strata(z)+copies, return_inverse=True)
    sizes = np.bincount(group)
    parts = np.split(np.argsort(group, kind="stable"), sizes.cumsum()[:-1])
    rng = np.random.default_rng(SEED+n)
    for part in parts:
        rng.shuffle(part)
    quota = 9*sizes//10
    print("Power, centers, aliases, strata, quota", n, len(z), np.count_nonzero(copies > 1),
          len(labels), quota.sum())
    masks = {}
    rules = dict(mean=mean, first=first, last=last, permuted=permuted, uniform=None)
    for name, score in rules.items():
        key = None if score is None else -np.rint(1e6*score).astype(np.int32)
        chosen = select_half(parts, quota, group, key)
        selected = sha256(z[chosen]).digest()
        print(n, name, "selected digest", selected.hex())
        digest.update(selected)
        masks[name] = chosen
    single = copies == 1
    for name in ("first", "last"):
        assert np.array_equal(masks["mean"][single], masks[name][single])
    print("Feature and selection CPU", n, process_time()-start)
    return z, copies, group, quota, masks


def prepare(path):
    start = process_time()
    controls()
    initial, passed, board = grid()
    print("Shared board CPU", process_time()-start, flush=True)
    source, _, tests, _ = split_panels(path)
    positions = initial.searchsorted(source).astype(np.int32)
    assert np.array_equal(initial[positions], source) and passed[positions].all()
    counts = np.bincount(board.ravel(), minlength=len(passed)).astype(np.int32)
    multiplicity = counts[positions]
    assert multiplicity.min() == 1 and multiplicity.max() == 9
    assert np.count_nonzero(multiplicity == 1) == 3_371_394
    print("40-bit product address counts", np.bincount(multiplicity).tolist())
    del source, positions, multiplicity

    interior = np.ones(len(passed), dtype=bool)
    for view in (board, board.T):
        interior[view[:RADIUS]] = False
        interior[view[-RADIUS:]] = False
    shuffled = permute(board)
    digest = sha256()
    panels = {}
    for n, rows in tests.items():
        before = process_time()
        screened = rows[direct_screen(rows, n)]
        assert len(screened) == {2: 387_571, 4: 193_823}[n]
        ranks = initial.searchsorted(screened).astype(np.int32)
        assert np.array_equal(initial[ranks], screened)
        keep = interior[ranks]
        print("Power, 16-bit products, aliases, excluded at edge, screen CPU", n, len(ranks),
              np.count_nonzero(counts[ranks] > 1), np.count_nonzero(~keep), process_time()-before)
        ranks = ranks[keep]
        panel = freeze(n, initial[ranks], ranks, counts[ranks], board, shuffled, passed, digest)
        panels[n] = screened, panel
    print("Frozen selection digest", digest.hexdigest(), flush=True)
    assert digest.hexdigest() == "76ee1a5581a6905881cd466a9510125f03fba448a149e65aafbb6a4ef7c88a79"
    return panels


def choice_bounds(group, quota, masks, hit):
    """Two in-sample ceilings at identical quotas, including an itemwise oracle."""
    size = np.bincount(group)
    primes = np.bincount(group[hit], minlength=len(size))
    exact = sum(Fraction(int(k)*int(h), int(m))
                for m, h, k in zip(size, primes, quota, strict=True))
    target = ceil(exact*100/99)
    choices = np.stack([masks[name] for name in ("first", "mean", "last")])
    counts = np.array([np.bincount(group[mask & hit], minlength=len(size)) for mask in choices])
    first = int(counts[0].sum())
    best = int(counts.max(axis=0).sum())
    union = choices.any(axis=0)
    available = np.bincount(group[union & hit], minlength=len(size))
    limit = int(np.minimum(available, quota).sum())

    # Split the lists explicitly and construct an optimal union selection.
    parts = np.split(np.argsort(group, kind="stable"), size.cumsum()[:-1])
    selected = np.zeros_like(hit)
    rebuilt = 0
    for part, k in zip(parts, quota, strict=True):
        rebuilt += max(np.count_nonzero(hit[part] & mask[part]) for mask in choices)
        pool = part[union[part]]
        assert len(pool) >= k
        order = np.concatenate((pool[hit[pool]], pool[~hit[pool]]))
        selected[order[:k]] = True
    assert np.array_equal(np.bincount(group[selected], minlength=len(size)), quota)
    assert np.count_nonzero(selected & hit) == limit and rebuilt == best
    assert first <= best <= limit <= hit.sum()
    assert (target-1)*99 < 100*exact <= target*99
    print("Required hits, first, best per stratum, best union, union fraction needed",
          target, first, best, limit, (target-first)/(limit-first) if limit > first else None)
    print("Oracle % tests saved", *(float(100*(1-exact/total)) for total in (best, limit)))


def evaluate(n, screened, panel):
    start = process_time()
    z, copies, group, quota, masks = panel
    positives = np.fromiter((v for v in memoryview(screened) if euler(v, n)), dtype="<u8")
    expected_digest = EVALUATION_TWO if n == 2 else PROVED[4]
    assert sha256(positives).hexdigest() == expected_digest
    hit = member(z, positives)
    print("Verified", n, expected_digest, "recovery CPU", process_time()-start)
    start = process_time()
    size = np.bincount(group)
    hits = np.bincount(group[hit], minlength=len(size))
    expected = hit*(quota/size)[group]
    assert np.isclose(expected.sum(), (hits*quota/size).sum())
    blocks, region = np.unique(z >> 30, return_inverse=True)
    draws, samples = random_control(size, hits, quota, len(blocks), SEED+100+n)
    print("Power, primes, interior primes, alias primes, matched, blocks, shuffle mean and SD",
          n, len(positives), hit.sum(), hit[copies > 1].sum(), expected.sum(), len(blocks),
          draws.mean(), draws.std())
    print("Rule, hits, misses, recall, yield, lift, limits, upper p, % tests saved")
    found = {}
    for name, mask in masks.items():
        selected = mask & hit
        total = selected.sum()
        found[name] = total
        ratio, low, high, tail = summary(region, samples, selected, expected, draws >= total)
        saved = 1-1/ratio
        print(name, total, hit.sum()-total, total/hit.sum(), total/mask.sum(),
              ratio, low, high, tail, 100*saved)
        if name == "mean":
            passed = saved >= .01 and low > 1 and tail < .025

    mean, first = masks["mean"], masks["first"]
    gained = np.count_nonzero(hit & mean & ~first)
    lost = np.count_nonzero(hit & first & ~mean)
    assert gained-lost == found["mean"]-found["first"]
    discordant = np.bincount(group[mean ^ first], minlength=len(size))
    assert np.all(discordant % 2 == 0)
    active = size > 1
    m, h, d = size[active], hits[active], discordant[active]
    sd = sqrt(np.sum(h*(m-h)*d/(m*(m-1))))
    print("Mean vs first, swaps, primes gained, lost, net, relative lift, matched SD",
          d.sum()//2, gained, lost, gained-lost, found["mean"]/found["first"], sd)
    choice_bounds(group, quota, masks, hit)
    print("Statistics CPU", process_time()-start)
    return bool(passed and found["mean"] > max(found["uniform"], found["permuted"]))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all consistency checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("live", type=Path, help="Sorted released 40-bit inventory")
    parser.add_argument("--labels", action="store_true", help="Evaluate frozen selections")
    args = parser.parse_args()
    panels = prepare(args.live)
    if args.labels:
        results = [evaluate(n, *panel) for n, panel in panels.items()]
        print("Advance to fresh data", results, all(results))
