"""Subsampling the peer rows of a pooled occupancy overlap, on synthetic masks."""

from time import process_time

import numpy as np

ROWS = 768
COLS = 16_384
WIDTH = 32
CENTER = 15
ANCHORS = COLS-WIDTH+1
PANEL = 164
SIZES = (2, 64, 1024, 16_384, 131_072)
SEEDS = range(20_261_220, 20_261_224)
DISPERSED = (20_261_224, 20_261_225)


def scores(early, later, peers):
    """Sum matched pixels, excluding self and replacing it when a spare is available."""
    spare = len(peers) < ROWS
    active = peers[:-1] if spare else peers
    counts = later[active].sum(axis=0, dtype=np.uint16)
    selected = np.zeros(ROWS, dtype=bool)
    selected[active] = True
    values = np.empty((ROWS, ANCHORS), dtype=np.uint16)
    hist = np.zeros(WIDTH*len(active)+2, dtype=np.int64)
    assert WIDTH*len(active)+1 < 2**16
    # Prefix sums may wrap, but every window difference fits in 16 bits.
    batch = 48
    work = np.empty((batch, COLS+1), dtype=np.uint16)
    work[:, 0] = 0
    for i in range(0, ROWS, batch):
        row = slice(i, i+batch)
        data = work[:, 1:]
        np.multiply(early[row], counts, out=data)
        if spare:
            own = selected[row]
            data[own] += early[row][own] & later[peers[-1]]
            data[own] -= later[row][own]
        else:
            data -= later[row]
        np.cumsum(data, axis=1, dtype=np.uint16, out=data)
        np.subtract(work[:, WIDTH:], work[:, :-WIDTH], out=values[row])
        # Zero is reserved for ineligible centers.
        values[row] += 1
        values[row] *= early[row, CENTER:CENTER+ANCHORS]
        hist += np.bincount(values[row].ravel(), minlength=len(hist))
    return values, hist


def leaders(values, hist, n):
    cumulative = np.cumsum(hist[::-1])
    cutoff = len(hist)-1-np.searchsorted(cumulative, n)
    assert cutoff > 0
    ids = np.flatnonzero(values >= cutoff)
    # Sort descending with stable row-major ties.
    order = np.argsort(~values.ravel()[ids], kind="stable")
    return ids[order[:n]]


def ranks(ids, values, hist):
    flat = values.ravel()
    result = []
    for i in ids:
        v = flat[i]
        result.append(int(1+hist[v+1:].sum()+np.count_nonzero(flat[:i] == v)))
    return result


def verify(early, late, order, sample, full, picks, top):
    """Check the optimized sums by counting each individual peer overlap."""
    cases = list(picks[:2])+list(top[:2])
    for row in (order[0], order[PANEL-1], order[PANEL]):
        cases.extend((row*ANCHORS, (row+1)*ANCHORS-1))
    for address in cases:
        row, start = divmod(address, ANCHORS)
        others = order[order != row]
        source = early[row, start:start+WIDTH]
        hits = np.count_nonzero(source & late[others, start:start+WIDTH], axis=1)
        assert (1+hits.sum())*source[CENTER] == full[row, start]
        assert (1+hits[:PANEL-1].sum())*source[CENTER] == sample[row, start]


def check_address_panel(early, late, full, seed):
    """Independently score 75 locations by reading only their 32-column panels."""
    rng = np.random.default_rng(seed+100)
    selected = rng.choice(ROWS*ANCHORS, size=75, replace=False)
    covered = np.zeros(COLS, dtype=bool)
    result = []
    for address in selected:
        row, start = divmod(address, ANCHORS)
        panel = slice(start, start+WIDTH)
        covered[panel] = True
        value = 0
        if early[row, start+CENTER]:
            column = np.count_nonzero(late[:, panel], axis=0)-late[row, panel]
            value = 1+int(column @ early[row, panel])
        result.append(value)
    assert np.array_equal(result, full.ravel()[selected])
    rank = np.lexsort((selected, -np.asarray(result)))
    assert selected[rank[0]] == min(selected, key=lambda i: (-int(full.flat[i]), i))
    requested = int(covered.sum())*ROWS
    assert requested <= 75*WIDTH*ROWS == 1_843_200
    print("distinct cells for 75 direct scores", requested)


def resolve(early, later, panel, shortlist):
    """Union requested cells, remove self-only uses, and rescore with just those replies."""
    rows, left = divmod(shortlist, ANCHORS)
    users = np.zeros_like(early)
    for j in range(WIDTH):
        users[rows, left+j] = True
    users &= early
    copies = users.sum(axis=0, dtype=np.uint16)
    needed = (copies > 0) & ((copies > 1) | ~users) & early
    known = later & needed
    needed[panel] = False
    extra = np.count_nonzero(needed)
    column = known.sum(axis=0, dtype=np.uint16)
    exact = np.zeros(len(shortlist), dtype=np.uint16)
    for j in range(WIDTH):
        col = left+j
        exact += early[rows, col]*column[col]-known[rows, col]
    return extra, exact


def permute(matrix, rows):
    # The same public relabeling applies to the early and later masks.
    base = 513*np.arange(COLS)
    for j, row in enumerate(rows):
        indices = (base+257*row) % COLS
        matrix[j] = matrix[j, indices]
    return matrix


def run(seed, dispersed=False):
    rng = np.random.default_rng(seed)
    t0 = process_time()
    early = rng.integers(5, size=(ROWS, COLS), dtype=np.uint8) < 4
    if dispersed:
        assert min(513, COLS-513*(WIDTH-1)) == 481
        permute(early, range(ROWS))
    order = rng.permutation(ROWS)
    panel, rest = order[:PANEL], order[PANEL:]
    assert len(panel)*COLS == 2_686_976
    late = np.zeros_like(early)

    def acquire(rows):
        draws = rng.integers(8, size=(len(rows), COLS), dtype=np.uint8) < 5
        if dispersed:
            permute(draws, rows)
        late[rows] = early[rows] & draws

    acquire(panel)
    observed = np.count_nonzero(early[panel])
    t1 = process_time()
    sample, h = scores(early, late, panel)
    picks = leaders(sample, h, SIZES[-1])
    t2 = process_time()

    # Complete the synthetic mask only after shortlisting.
    acquire(rest)
    t3 = process_time()
    full, g = scores(early, late, order)
    top = leaders(full, g, 3)
    positions = ranks(top[:2], sample, h)
    full_values = full.ravel()[top]
    sampled = sample.ravel()[picks[:3]]
    t4 = process_time()
    print("seed, live centers, panel late cells, nonpanel late cells",
          seed, int(g[1:].sum()), observed, np.count_nonzero(early[rest]))
    print("full scores, ties at second, sample ranks of winners",
          list(map(int, full_values-1)), int(g[full_values[1]]), positions)
    verify(early, late, order, sample, full, picks, top)
    check_address_panel(early, late, full, seed)
    print("tie rank ranges of full winners in sample",
          [(int(1+h[v+1:].sum()), int(h[v:].sum())) for v in sample.ravel()[top[:2]]])
    print("sample scores, ties at second, full ranks of sample top two",
          list(map(int, sampled-1)), int(h[sampled[1]]), ranks(picks[:2], full, g))
    print("seconds early and panel, sample ranking, late completion, full ranking",
          *[round(t, 5) for t in (t1-t0, t2-t1, t3-t2, t4-t3)])
    for n in SIZES:
        t = process_time()
        extra, exact = resolve(early, late, panel, picks[:n])
        assert np.array_equal(exact+1, full.ravel()[picks[:n]])
        winners = picks[np.lexsort((picks[:n], ~exact))[:2]]
        recall = sum(i in winners for i in top[:2])
        assert recall == sum(rank <= n for rank in positions)
        boundary = sample.ravel()[picks[n-1]]
        tied = int(h[boundary])
        print("size, hits, cutoff ties, extra cells, resolving seconds",
              n, recall, tied, extra, round(process_time()-t, 5))


if __name__ == "__main__":
    for seed in SEEDS:
        run(seed)
    for seed in DISPERSED:
        run(seed, dispersed=True)
