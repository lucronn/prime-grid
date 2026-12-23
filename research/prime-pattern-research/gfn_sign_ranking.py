"""Two frozen tests of a local sign score on direct GFN prime labels."""

from dataclasses import dataclass
from hashlib import sha256
from math import isqrt, log1p
from time import process_time_ns as clock

from gmpy2 import powmod
import numpy as np

from structure import primes_through


BLOCKS = 128
WIDTH = 384
QUOTA = 15
REPS = 9999
SEED = 20261221996
PRIMES = primes_through(1 << 14)


@dataclass
class Panel:
    s: int
    j: int
    values: np.ndarray
    groups: np.ndarray
    exact: np.ndarray
    final: np.ndarray
    priority: np.ndarray
    arms: dict
    costs: dict


def digest(values):
    return sha256(np.asarray(values, dtype="<u4").tobytes()).hexdigest()


def screen(ds, s, j, positions):
    keep = np.ones(len(ds), dtype=bool)
    for q in positions:
        residue = (ds << s) % q
        for _ in range(j):
            residue = residue*residue % q
        keep &= residue != q-1
    return keep


def scores(ds, j, positions):
    score = np.zeros(len(ds), dtype=np.int64)
    for q in positions:
        k = q >> (j+1)
        squares = np.zeros(q, dtype=bool)
        residues = np.arange(1, (q+1)//2)
        squares[residues*residues % q] = True
        index = ds % q
        match = (index != 0) & (squares[index] == (k % 2 == 0))
        score += match*round((1 << 40)*log1p(1/(k-1)))
    return score


def verify(ds, s, j, positions, score, keep):
    direct = np.zeros_like(score)
    hits = np.zeros_like(keep)
    for q in positions:
        k = q >> (j+1)
        euler = np.array([pow(d, (q-1)//2, q) for d in range(q)])
        compatible = euler[ds % q] == (q-1 if k % 2 else 1)
        direct += compatible*round((1 << 40)*log1p(1/(k-1)))
        powers = np.array([pow(d << s, 1 << j, q) for d in range(q)])
        hit = powers[ds % q] == q-1
        assert np.all(compatible[hit])
        hits |= hit
    assert np.array_equal(score, direct) and np.array_equal(keep, ~hits)


def choose(order, groups, limit, live=None):
    if live is not None:
        order = order[live[order]]
    ids = groups[order]
    starts = np.r_[0, np.flatnonzero(np.diff(ids))+1]
    ranks = np.arange(len(ids))-np.repeat(starts, np.diff(np.r_[starts, len(ids)]))
    return order[ranks < limit]


def prepare(first, s, j):
    start = clock()
    raw = np.arange(first, first+WIDTH*BLOCKS, 2, dtype=np.int64)
    assert raw[-1] < 1 << s
    squarefree = raw % 3 != 0
    for p in primes_through(isqrt(int(raw[-1])))[2:]:
        squarefree &= raw % (p*p) != 0
    ds = raw[squarefree]
    order = 2 << j
    positions = [q for q in PRIMES if (q-1) % order == 0]
    early = [q for q in positions if q < 8*order]
    middle = [q for q in positions if 8*order < q < 128*order]
    late = [q for q in positions if 128*order < q < 512*order]
    ds = ds[screen(ds, s, j, early)]
    groups = (ds-first)//WIDTH
    assert np.bincount(groups, minlength=BLOCKS).min() >= 32
    tie = np.random.default_rng(SEED+j).random(len(ds))
    common = clock()-start
    start = clock()
    random = np.lexsort((tie, groups))
    rand_time = clock()-start
    start = clock()
    score = scores(ds, j, middle)
    ranked = np.lexsort((tie, score, groups))
    rank_time = clock()-start
    start = clock()
    exact = screen(ds, s, j, middle)
    exact_time = clock()-start
    start = clock()
    final = exact.copy()
    final[exact] = screen(ds[exact], s, j, late)
    late_time = clock()-start
    arms, costs = {}, {}
    for name, priority, fee in (("random", random, rand_time), ("sign", ranked, rank_time)):
        for suffix, live, extra in (("", None, 0), ("+128", exact, exact_time)):
            start = clock()
            arms[name+suffix] = choose(priority, groups, QUOTA, live)
            costs[name+suffix] = common+fee+extra+(clock()-start)
        start = clock()
        short = choose(priority, groups, 32)
        valid = screen(ds[short], s, j, middle)
        left = choose(short[valid], groups, QUOTA)
        arms[name+"32"] = left
        costs[name+"32"] = common+fee+(clock()-start)
        assert np.array_equal(valid, exact[short])
    start = clock()
    arms["random+512"] = choose(random, groups, QUOTA, final)
    costs["random+512"] = common+rand_time+exact_time+late_time+(clock()-start)
    verify(ds, s, j, middle, score, exact)
    print("Parameters, raw, eligible, survivors, exact, final, prime positions", s, j, len(raw),
          squarefree.sum(), len(ds), exact.sum(), final.sum(), len(early), len(middle), len(late))
    print("Common, random order, sign order, exact screen and extension CPU ms",
          *(round(v/1e6, 5) for v in (common, rand_time, rank_time, exact_time, late_time)))
    print("Primary and raw sign D hashes", digest(np.sort(ds[arms["sign+128"]])),
          digest(np.sort(ds[arms["sign"]])))
    return Panel(s, j, ds, groups, exact, final, ranked, arms, costs)


def label(panel):
    flags = np.zeros(len(panel.values), dtype=bool)
    times = np.empty(len(flags), dtype=np.int64)
    replay = 0
    for i, d in enumerate(panel.values.tolist()):
        before = clock()
        n = (d << panel.s)**(1 << panel.j)+1
        assert n % 12 == 5 and n < 1 << (2*panel.s*(1 << panel.j))
        flags[i] = powmod(3, n//2, n) == n-1
        if flags[i]:
            check = clock()
            assert pow(3, n//2, n) == n-1
            replay += clock()-check
        times[i] = clock()-before
    assert np.all(panel.final[flags])
    print("Primes, total CPU ms, positive replay ms and D/flag hash", flags.sum(),
          round(times.sum()/1e6, 4), round(replay/1e6, 4), digest(np.column_stack((panel.values, flags))))
    return flags, times


def evaluate(panel):
    flags, times = label(panel)
    sizes = np.bincount(panel.groups[panel.exact], minlength=BLOCKS)
    positive = np.bincount(panel.groups[flags], minlength=BLOCKS)
    quota = np.minimum(sizes, QUOTA)
    expected = positive*quota/sizes
    summary = {}
    for name, idx in panel.arms.items():
        hits = np.bincount(panel.groups[idx[flags[idx]]], minlength=BLOCKS)
        charged = panel.costs[name]+times[idx].sum()
        missed = int(flags.sum()-hits.sum())
        print(name, "slots, hits, successful blocks, recall, missed, CPU ms, discarded ms",
              len(idx), hits.sum(), np.count_nonzero(hits), round(hits.sum()/flags.sum(), 6),
              missed, round(charged/1e6, 3), round((times.sum()-times[idx].sum())/1e6, 3))
        summary[name] = hits
    hits = summary["sign+128"]
    baseline = summary["random+512"]
    primary = panel.arms["sign+128"]
    print("Selected prime D hash", digest(np.sort(panel.values[primary[flags[primary]]])))
    rng = np.random.default_rng(SEED+panel.j)
    rng.random(len(flags))
    null = rng.hypergeometric(positive, sizes-positive, quota, size=(REPS, BLOCKS)).sum(axis=1)
    p = (1+np.count_nonzero(null >= hits.sum()))/(REPS+1)
    resample = rng.integers(0, BLOCKS, size=(REPS, BLOCKS))
    ratio = hits[resample].sum(axis=1)/expected[resample].sum(axis=1)
    ci = np.quantile(ratio, [.025, .975])
    lift = hits.sum()/expected.sum()
    print("Primary expected, lift, 95% paired interval, shuffle p and range", expected.sum(),
          lift, ci, p, np.quantile(null, [.025, .975]))
    live = panel.priority[panel.exact[panel.priority]]
    groups = np.split(live, sizes.cumsum()[:-1])
    first = [int(np.argmax(flags[g]))+1 for g in groups if np.any(flags[g])]
    print("Occupied blocks and first-hit quartiles", len(first), np.quantile(first, [.25, .5, .75]))
    print("Gate", lift >= 1.1 and ci[0] > 1 and p < .025 and hits.sum() >= baseline.sum()
          and np.count_nonzero(hits) >= np.count_nonzero(baseline))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all arithmetic checks")
    panels = (prepare(1048577, 22, 3), prepare(1572865, 23, 4))
    for panel in panels:
        evaluate(panel)
