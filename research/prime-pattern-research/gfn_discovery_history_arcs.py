"""Exact transfer and oracle ceilings for common intervals of screened survivor ranks."""

from collections import Counter, defaultdict
from dataclasses import dataclass
from fractions import Fraction as F
from hashlib import sha256
from math import comb, log
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from time import monotonic, process_time

import numpy as np

import gfn_discovery_history as history


@dataclass(frozen=True)
class Group:
    block: int
    size: int
    hits: tuple[int, ...]
    cut: int

    def missed(self, phase):
        start = int(phase*self.size)+1
        return sum((rank-start) % self.size < self.cut for rank in self.hits)


def census():
    root = Path(__file__).resolve().parent
    assert sha256((root/"gfn_discovery_history.tsv").read_bytes()).hexdigest() == history.SNAPSHOT
    with TemporaryDirectory() as tmp:
        exe = Path(tmp)/"historical"
        start = monotonic()
        run(["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-pedantic",
             root/"gfn_discovery_history_check.cpp", "-o", exe], check=True, timeout=25)
        built = monotonic()
        result = run([exe], cwd=root, text=True, capture_output=True, check=True, timeout=15)
        print("Build and census wall seconds", round(built-start, 4), round(monotonic()-built, 4))
    assert sha256(result.stdout.encode()).hexdigest() == history.STRATA
    ranks = defaultdict(list)
    digest = sha256()
    for line in result.stderr.splitlines():
        if line.startswith("rank "):
            digest.update((line+"\n").encode())
            n, b, rank = map(int, line.split()[1:])
            ranks[n, b//history.BLOCK].append(rank)
    assert digest.hexdigest() == history.RANKS
    totals = Counter()
    for line in result.stdout.splitlines():
        level, block, _, depth, count, _ = map(int, line.split())
        if depth == 27:
            totals[level, block] += count
    panels = defaultdict(list)
    for (level, block), size in sorted(totals.items()):
        height = (1 << level)*log(history.BLOCK*(block+.5))
        count = int(size*history.EULER*27/height+.5)
        c = size//count
        slots = [[] for _ in range(count)]
        for i in ranks[level, block]:
            g, j = divmod(i, c)
            slots[g].append(j)
        panels[level].extend(Group(block, c, tuple(row), c//10) for row in slots)
    for n, expected in ((16, (2770, 75144977, 1903, 1378)), (17, (869, 44393280, 630, 436))):
        rows = panels[n]
        assert (len(rows), sum(r.size for r in rows), sum(len(r.hits) for r in rows),
                sum(bool(r.hits) for r in rows)) == expected
    return panels


def fit(rows):
    """A rank i is skipped on [(i-d)/c,i/c), with endpoints taken modulo one."""
    changes = defaultdict(Counter)
    for index, group in enumerate(rows):
        c = group.size
        for rank in group.hits:
            changes[F((rank-group.cut) % c, c)][index] += 1
            changes[F(rank, c)][index] -= 1
    active = [g.missed(F(0)) for g in rows]
    losses = sum(v == len(g.hits) > 0 for g, v in zip(rows, active, strict=True))
    missed = sum(active)
    best = losses, missed, F(0)
    for phase in sorted(changes):
        if not phase:
            continue
        for index, delta in changes[phase].items():
            size = len(rows[index].hits)
            losses -= active[index] == size
            active[index] += delta
            assert 0 <= active[index] <= size
            losses += active[index] == size
            missed += delta
        best = min(best, (losses, missed, phase))
    return best


def evaluate(rows, phase, *, seed=None):
    reports = kept = occupied = single = multiple = quota = 0
    expected = 0.
    law = np.ones(1)
    delta, sizes = Counter(), Counter()
    for row in rows:
        c, hits, cut = row.size, len(row.hits), row.cut
        lost = row.missed(phase)
        reports += hits
        kept += hits-lost
        occupied += hits > lost
        single += hits == lost == 1
        multiple += hits == lost > 1
        quota += c-cut
        expected += hits*(c-cut)/c
        miss = comb(cut, hits)/comb(c, hits)
        sizes[row.block] += 1
        delta[row.block] += int(hits > lost)-(1-miss)
        if hits:
            law = np.convolve(law, (miss, 1-miss))
    print("Phase, tests, reports kept/missed, recall, lift, occupied, lost single/multiple",
          phase, quota, kept, reports-kept, kept/reports, kept/expected, occupied, single, multiple)
    if seed is not None:
        assert abs(law.sum()-1) < 1e-10
        blocks = sorted(sizes)
        gain = np.array([delta[b] for b in blocks])
        count = np.array([sizes[b] for b in blocks])
        draws = np.random.default_rng(seed).integers(len(blocks), size=(8191, len(blocks)))
        boot = gain[draws].sum(axis=1)/count[draws].sum(axis=1)
        lo, hi = np.quantile(boot, [.025, .975])
        p = law[occupied:].sum()
        mean = law @ np.arange(len(law))
        assert abs(occupied-mean-gain.sum()) < 1e-9
        print("Expected occupancy, p, gain and 95% interval pp, advance",
              mean, p, 100*gain.sum()/len(rows), 100*lo, 100*hi,
              bool(p < .025 and lo > 0 and occupied >= 436 and kept >= 630))
    return single+multiple, reports-kept


def extend(rows, phase):
    """Apply 29 bits inside the original groups, keeping the same test caps."""
    from itertools import groupby
    from gfn_discovery_history_gaps import masks

    lo, hi = history.WINDOWS[17]
    flags, positives = masks(17, lo, hi, history.reports(17, lo, hi))
    filtered = []
    counts = np.zeros((3, 2), dtype=np.int64)
    for block, members in groupby(rows, key=lambda r: r.block):
        groups = list(members)
        base = block*history.BLOCK
        first = (base-lo)//16
        common, mid, late = np.unpackbits(flags[:, first:first+history.BLOCK//16], axis=1,
                                          bitorder="little")
        common[-(base//2)%3::3] = 1
        ranks = np.flatnonzero(common == 0)
        c = len(ranks)//len(groups)
        assert all(row.size == c for row in groups)
        report = positives[(positives >= base) & (positives < base+history.BLOCK)]
        indices = ranks[:len(groups)*c].reshape(len(groups), c)
        positions = np.searchsorted(ranks, (report-base)//2)
        assert np.array_equal(2*ranks[positions]+base, report)
        early = mid[indices] == 0
        final = early & (late[indices] == 0)
        skip = (np.arange(c)-int(phase*c)-1) % c < c//10
        assert skip.sum() == c//10 and final.ravel()[positions].all()
        counts[0] += [len(groups)*skip.sum(), len(groups)*(c-skip.sum())]
        for j, live in enumerate((early, final), 1):
            omitted = live[:, skip].sum()
            counts[j] += [omitted, live.sum()-omitted]
        for g, row in enumerate(groups):
            assert tuple(positions[positions//c == g] % c) == row.hits
            hits = tuple(int(early[g, :i].sum()) for i in row.hits)
            v = int(early[g].sum())
            filtered.append(Group(block, v, hits, max(0, v-c+row.cut)))
    assert counts.sum(axis=1).tolist() == [44393280, 41330445, 39874561]
    assert sum(r.size-r.cut for r in filtered) == 39954396
    print("Inside/outside the 27-bit cut at 27, 29, 30", counts.tolist())
    print("Survival fractions by band", (counts[1:]/counts[0]).tolist())
    return filtered


class ArcOracle:
    """Branch on a protected report phase whenever relaxed optimal arcs lose a group."""

    def __init__(self, groups):
        self.total = sum(r.size for r in groups)
        phases = [tuple(F(i, r.size) for i in r.hits) for r in groups if r.hits]
        index = {p: j for j, p in enumerate(sorted({p for row in phases for p in row}))}
        self.groups = [tuple(index[p] for p in row) for row in phases]
        self.required = {row[0] for row in self.groups if len(row) == 1}
        assert self.required
        counts = Counter(r.size for r in groups)
        self.before, self.through = [], []
        for p in index:
            a, b = p.as_integer_ratio()
            self.before.append(sum(n*((a*c+b-1)//b) for c, n in counts.items()))
            self.through.append(sum(n*(a*c//b+1) for c, n in counts.items()))

    def gaps(self, protected):
        """Each integer weight counts positions strictly between two required phases."""
        fixed = sorted(protected)
        intervals = []
        for i, j in zip(fixed, fixed[1:]+fixed[:1], strict=True):
            size = self.before[j]-self.through[i]
            if i >= j:
                size += self.total
            assert size >= 0
            intervals.append((size, i, j))
        return sorted(intervals, reverse=True)

    def solve(self, k, target=None):
        # Protect every report as an initial feasible solution.
        lower = sum(t[0] for t in self.gaps(range(len(self.before)))[:k])
        upper = sum(t[0] for t in self.gaps(self.required)[:k])
        stack = [self.required]
        nodes = 0
        while stack and nodes < 2000:
            if target is not None and (lower >= target or upper < target):
                break
            fixed = stack.pop()
            nodes += 1
            chosen = self.gaps(fixed)[:k]
            saved = sum(t[0] for t in chosen)
            if saved <= lower:
                continue
            removed = set()
            for _, i, j in chosen:
                if i >= j:
                    removed.update(range(i+1, len(self.before)))
                    removed.update(range(j))
                else:
                    removed.update(range(i+1, j))
            conflict = next((row for row in self.groups if removed.issuperset(row)), None)
            if conflict is None:
                lower = saved
            else:
                stack.extend(fixed.union([p]) for p in conflict)
        return lower, upper if stack else lower, nodes


def oracle(rows):
    solver = ArcOracle(rows)
    for k in (1, 4, 8):
        low, high, nodes = solver.solve(k)
        print("Arcs, saved bounds, %, speedup cap, nodes", k, low, high,
              100*low/solver.total, 100*high/solver.total, solver.total/(solver.total-high), nodes)
    target = (solver.total+9)//10
    for k in range(1, len(solver.required)+1):
        low, high, nodes = solver.solve(k, target)
        if high >= target:
            print("First possible k for 10%, target, lower, upper, nodes", k, target, low, high, nodes)
            assert low >= target
            return
    raise AssertionError("no admissible crossing")


def finite():
    """Check the relaxation, branching and phase boundaries on entire tiny circles."""
    rng = np.random.default_rng(20261221735)
    nodes = splits = 0
    for _ in range(64):
        rows = [Group(0, 4, (int(rng.integers(4)),), 0)]
        for c in (3, 4, 5):
            hits = rng.choice(c, size=2, replace=False)
            rows.append(Group(0, c, tuple(map(int, hits)), 0))
        oracle = ArcOracle(rows)
        weights = Counter(F(i, r.size) for r in rows for i in range(r.size))
        phases = sorted(weights)
        protected = [sum(1 << phases.index(F(i, r.size)) for i in r.hits) for r in rows]
        best = [0]*4
        for mask in range(1 << len(phases)):
            if any(mask & p == p for p in protected):
                continue
            line = [(mask >> i) & 1 for i in range(len(phases))]
            arcs = sum(v and not line[i-1] for i, v in enumerate(line))
            saved = sum(v*weights[p] for v, p in zip(line, phases, strict=True))
            for k in range(arcs, 4):
                best[k] = max(best[k], saved)
        for k in (1, 2, 3):
            low, high, count = oracle.solve(k)
            assert low == high == best[k]
            nodes += count
            splits += count > 1
        larger = [Group(0, r.size*5, tuple(i*5 for i in r.hits), r.size//2) for r in rows]
        options = {F(i, r.size) for r in larger for i in range(r.size)}
        brute = []
        for phase in options:
            missed = [r.missed(phase) for r in larger]
            lost = sum(v == len(r.hits) for r, v in zip(larger, missed, strict=True))
            brute.append((lost, sum(missed), phase))
        assert min(brute) == fit(larger)
    assert splits
    print("Exhaustive optima, nodes, nontrivial trees, sweeps", 192, nodes, splits, 64)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic and inventory checks")
    finite()
    panels = census()
    start = process_time()
    train = fit(panels[16])
    assert evaluate(panels[16], train[2]) == train[:2]
    print("Fit CPU", process_time()-start)
    start = process_time()
    evaluate(panels[17], train[2], seed=20261221734)
    print("Transfer and controls CPU", process_time()-start)
    test = fit(panels[17])
    assert evaluate(panels[17], test[2]) == test[:2]
    for level, groups in panels.items():
        start = process_time()
        print("Oracle at n", level)
        oracle(groups)
        print("Oracle CPU", process_time()-start)
    assert train[2] == F(1255, 4471)
    start = process_time()
    deeper = extend(panels[17], train[2])
    print("Extension and cross-check CPU", process_time()-start)
    start = process_time()
    evaluate(deeper, train[2], seed=20261221736)
    print("Combined transfer and controls CPU", process_time()-start)
