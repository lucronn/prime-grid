"""Minimum live half-fields with 40 column slots and 12 carry warps per block.

Each of 128 tiles needs 22 inverses before its first carry and 22 forwards
after its last. The 11 odd halves of tile 127 also seed tile zero. A half
is live from its inverse through its forward, including both epochs.
"""


TILES, WIDTH, SEAM = 128, 22, 11
ROWS, WARPS, BLOCKS = 13, 12, 40
JOBS = TILES*WIDTH
CARRIES = TILES*ROWS


def lower_bound(epochs):
    """Write I,F for cumulative columns, T=I+F and L>=I[e]-F[e-1]."""
    assert 141 <= epochs <= 144
    # At j=E-5, at most three carry epochs remain, then two after j+1.
    # At least 126 and 127 tiles have started. Their inverses precede
    # those starts. Thus T[j-1] >= I[j-1]+I[j]-L >= 5588-L.
    j = epochs-5
    started = [(CARRIES-k*WARPS+ROWS-1)//ROWS for k in (3, 2)]
    assert started == [126, 127]
    required = 2*SEAM+WIDTH*sum(started)
    # T[j-1] <= 40j. Also F[2]=0 and F[3]<=22, hence T[3]<=L+22.
    prefix = required-BLOCKS*j
    interior = (required-WIDTH-BLOCKS*(j-4)+1)//2

    # Under tile-major packing, first starts are distinct and each tile
    # spans at least two epochs. The first 127 starts lie in 1..E-4.
    # At most 14 runs force ten consecutive starts s..s+9 from epoch e.
    runs = epochs-4-(TILES-1)+1
    assert TILES-1 > 9*runs
    # T[e+7] >= 2*11+22*(2s+19)-L and T[e+2] <= L+22*(2s+1).
    # Only five more column epochs fit between the two totals.
    streak = (2*SEAM+18*WIDTH-5*BLOCKS)//2
    return max(prefix, interior, streak)


def search(epochs, cap):
    """State (inverse count, carry jobs in one 13-row block) -> most forwards.

    After p carry jobs at least ceil(p/13) tiles started and at most
    floor(p/13) finished. Tile-major packing attains both bounds, with no
    repeated row in any group of at most 12 jobs. Advancing as many as
    possible only enlarges the next forward allowance. At equal inverse
    count, larger progress and more forwards dominate smaller values.
    """
    states = {(0, 0): 0}
    parents = []
    for e in range(epochs):
        min_columns = 2*JOBS-BLOCKS*(epochs-1-e)
        min_progress = CARRIES-WARPS*max(0, epochs-2-e)
        best = {}
        successors = {}
        parent = {}
        for (inv, p), fwd in sorted(states.items(), reverse=True):
            if fwd <= best.get(inv, -1):
                continue
            best[inv] = fwd
            ready = TILES if inv == JOBS else max(0, (inv-SEAM)//WIDTH)
            q = min(p+WARPS, ready*ROWS)
            if q < min_progress:
                continue
            available = WIDTH*(p//ROWS)
            first = max(inv, min_columns-available)
            last = min(JOBS, inv+BLOCKS, fwd+cap)
            for new_inv in range(first, last+1):
                new_fwd = min(available, fwd+BLOCKS-(new_inv-inv))
                key = new_inv, q
                if new_fwd > successors.get(key, -1):
                    successors[key] = new_fwd
                    parent[key] = inv, p, fwd
        if not successors:
            return None
        parents.append(parent)
        states = successors

    if states.get((JOBS, CARRIES)) != JOBS:
        return None
    trace = []
    inv, p, fwd = JOBS, CARRIES, JOBS
    for parent in reversed(parents):
        i, q, f = parent[inv, p]
        trace.append((inv-i, fwd-f, p-q))
        inv, p, fwd = i, q, f
    return trace[::-1]


def replay(trace):
    """Expand a witness to physical tasks and the 512 ordered row streams."""
    seam = list(range(JOBS-WIDTH+1, JOBS, 2))
    order = seam + list(range(JOBS-WIDTH)) + list(range(JOBS-WIDTH, JOBS, 2))
    assert sorted(order) == list(range(JOBS))
    inverse = [None]*JOBS
    forward = []
    progress = [0]*512
    issued = p = peak = 0
    for e, (ni, nf, count) in enumerate(trace):
        assert ni >= 0 and nf >= 0 and ni+nf <= BLOCKS and 0 <= count <= WARPS
        for task in order[issued:issued+ni]:
            inverse[task] = e
        issued += ni
        peak = max(peak, issued-len(forward))
        forward.extend([e]*nf)
        touched = set()
        for job in range(p, p+count):
            tile, r = divmod(job, ROWS)
            for b in range(BLOCKS):
                if b >= 32 and r == 12:
                    continue
                row = 12*b+min(b, 32)+r
                assert row not in touched and progress[row] == tile
                touched.add(row)
                progress[row] += 1
        p += count
    assert issued == len(forward) == JOBS and progress == [TILES]*512

    carries = [e for e, (_, _, count) in enumerate(trace) for _ in range(count)]
    assert len(carries) == CARRIES and max(inverse[j] for j in seam) < carries[0]
    for task in range(JOBS):
        start = task//WIDTH*ROWS
        assert inverse[task] < carries[start] and carries[start+ROWS-1] < forward[task]
    return peak


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the schedule checks")
    for epochs in range(141, 145):
        cap = lower_bound(epochs)
        assert search(epochs, cap-1) is None
        witness = search(epochs, cap)
        assert witness is not None and len(witness) == epochs and replay(witness) == cap
        print(f"{epochs} epochs, minimum live half-fields {cap}, rejected {cap-1}")
