"""Audit exact deductions in one withheld rectangle of each released band."""

from collections import defaultdict
from hashlib import sha256
from time import process_time

import numpy as np

from gfn_family_four_overlays import SEED, lines, partners


def folds(grid, seed):
    rng = np.random.default_rng(seed)
    train, test = np.array_split(rng.permutation(len(grid)), 2)
    hidden = np.zeros(len(grid), dtype=bool)
    hidden[test] = True
    peers = partners(grid[:, train], rng)
    return hidden, [[set(map(int, row)) for row in selection] for selection in peers]


def components(edges, rows, cols):
    """Union-find on the visible graph with separate namespaces for the two axes."""
    parent = {}

    def root(x):
        parent.setdefault(x, x)
        while x != parent[x]:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for i, j in edges:
        parent[root(i)] = root(~j)
    by_component = defaultdict(list)
    for x in list(parent):
        if x < 0 and cols[~x]:
            by_component[root(x)].append(~x)
    return {(i, j) for i in parent if i >= 0 and rows[i] for j in by_component[root(i)]}


def infer(edges, rows, cols, row_peers, col_peers):
    """Enumerate a rectangle's paths using only hits in the other three."""
    across, down = defaultdict(set), defaultdict(set)
    for i, j in edges:
        assert not (rows[i] and cols[j])
        across[i].add(j)
        down[j].add(i)
    matched, random, direct, closure = set(), set(), set(), set()
    for i, neighbors in across.items():
        if not rows[i]:
            continue
        seen = {i}
        pending = [i]
        while pending:
            node = pending.pop()
            for j in across[node]:
                if cols[j]:
                    closure.add((i, j))
                for other in down[j]:
                    if other not in seen:
                        seen.add(other)
                        pending.append(other)
        for left in neighbors:
            for other in down[left]:
                if rows[other]:
                    continue
                for j in across[other]:
                    if not cols[j]:
                        continue
                    direct.add((i, j))
                    for arm, answers in enumerate((matched, random)):
                        if other in row_peers[arm][i] or left in col_peers[arm][j]:
                            answers.add((i, j))
    assert closure == components(edges, rows, cols)
    assert matched <= direct <= closure and random <= direct
    return matched, random, direct, closure


def audit(band, eligible, x, y, rows, cols, row_peers, col_peers):
    active = band[eligible[band[:, 1], band[:, 2]]]
    hidden = rows[active[:, 1]] & cols[active[:, 2]]
    known = active[~hidden]
    boundaries = np.flatnonzero(np.diff(known[:, 0]))+1
    inferred = [set() for _ in range(4)]
    start = process_time()
    for group in np.split(known, boundaries):
        t = int(group[0, 0])
        assert np.all(group[:, 0] == t)
        edges = list(zip(group[:, 1].tolist(), group[:, 2].tolist(), strict=True))
        answers = infer(edges, rows, cols, row_peers, col_peers)
        for out, cells in zip(inferred, answers, strict=True):
            out.update((t, i, j) for i, j in cells if eligible[i, j])
    print("Path and component CPU", process_time()-start)
    for t, i, j in inferred[-1]:
        q = 1+(t << 24)
        z = int(x[i])*int(y[j])
        assert pow(4*z**4, 1 << 21, q) == q-1
    actual = set(map(tuple, active[hidden].tolist()))
    assert inferred[-1] <= actual
    count = int(eligible[rows][:, cols].sum())
    removed = len({(i, j) for _, i, j in actual})
    print("Withheld candidates, visible hits, withheld hits and removals",
          count, len(known), len(actual), removed)
    for name, hits in zip(("matched", "random", "three", "all"), inferred, strict=True):
        distinct = len({(i, j) for _, i, j in hits})
        print(name, "prime contacts, candidates, percent of removals",
              len(hits), distinct, round(100*distinct/removed, 6))


def main():
    board, _, _ = lines.training()
    x, y = (np.array(list(axis), dtype="<u8") for axis in lines.grid.axes())
    start = process_time()
    cols, row_peers = folds(board, SEED)
    rows, col_peers = folds(board.T, SEED+1)
    print("First-fold matches CPU", process_time()-start)
    ts = [t for t in lines.census.progression() if t >= 256]
    hits = lines.census.direct(x, y, ts)
    start = 0
    for depth, eligible in ((36, board > 0), (40, board == 2)):
        stop = int(hits[:, 0].searchsorted(1 << (depth-24)))
        assert sha256(hits[:stop]).hexdigest() == lines.REFERENCE[depth][1]
        print("Cut", depth)
        audit(hits[start:stop], eligible, x, y, rows, cols, row_peers, col_peers)
        start = stop


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    main()
