"""Look for repeated sixfold marks and test the winning shift on a second annulus."""
from hashlib import sha256
from math import isqrt
from time import process_time

import numpy as np
from flint import ctx

from grid_companion_powers import viewer_sieve
from grid_eisenstein_150m import remainders
from grid_order_new_theta36_chunkextend import END, EXPECTED, EXPONENT, LIMIT, build_wheel, odd_root


MID = 154_000_000
STEP = 500_000
PITCH = 32768


def locations():
    """Map each eligible trial prime to its oriented norm cell."""
    last = END-(END-1) % 6
    size = (last-LIMIT+5)//6
    line = viewer_sieve(END, f"process.stdout.write(primeProgression({last},{size},6).reverse());")
    p = LIMIT+1+6*np.flatnonzero(np.frombuffer(line, dtype=np.uint8))
    assert p.size == 212_179 and p[0] == 150_000_001
    r, common, _ = build_wheel()
    residues = remainders(p.astype(np.uint32), r)
    inputs = list(zip(p.tolist(), residues.tolist(), strict=True))
    b = np.array([odd_root(t, s) for t, s in inputs])
    q = np.array([s*pow(3, EXPONENT, t) % t for t, s in inputs])
    zeta = (1+6*q*b) % p
    zeta = (zeta+(zeta % 2)*p)//2
    assert np.all((zeta*zeta-zeta+1) % p == 0)
    hit = np.array([m <= LIMIT and common % m == 0 for m in b.tolist()])
    records = np.column_stack([p[hit], b[hit]]).astype("<u4")
    assert tuple(records[0]) == (150_000_157, 63_476_353)
    assert sha256(records.tobytes()).hexdigest() == EXPECTED

    # Solve 4p = (2a+c)^2 + 3c^2 in one half of the sector, then orient.
    lookup = np.full(END-LIMIT, -1, dtype=np.int32)
    lookup[p-LIMIT-1] = np.arange(p.size)
    a, c = np.zeros((2, p.size), dtype=np.int64)
    for row in range(1, isqrt(END//3)+1):
        first = max(row, (isqrt(4*LIMIT-3*row*row)-row)//2+1)
        last = (isqrt(4*END-3*row*row)-row)//2
        col = np.arange(first, last+1)
        ix = lookup[col*col+row*col+row*row-LIMIT-1]
        keep = ix >= 0
        a[ix[keep]] = col[keep]
        c[ix[keep]] = row
    assert np.all((a > c) & (c > 0) & (a*a+a*c+c*c == p))
    reverse = (a+zeta*c) % p != 0
    a[reverse], c[reverse] = c[reverse], a[reverse]
    assert np.all((a+zeta*c) % p == 0)
    print("First trial exclusion p, b, a, c", *(int(x[hit][0]) for x in (p, b, a, c)))
    return p, b, a, c, hit


def cells(lookup, order, da, dc):
    target = lookup+PITCH*da+dc
    index = np.searchsorted(lookup, target)
    keep = (index < len(lookup)) & (lookup[np.minimum(index, len(lookup)-1)] == target)
    return order[keep], order[index[keep]]


def scan(p, a, c, hit, chosen=None):
    """Pairwise expectation given the actual hit count in each half-million band."""
    lower = LIMIT if chosen is None else MID
    band = (p-lower-1)//STEP
    size = np.bincount(band)
    mark = np.bincount(band[hit], minlength=len(size))
    rate = mark/size
    mean = np.outer(rate, rate)
    np.fill_diagonal(mean, rate*(mark-1)/(size-1))
    moves = [(da, dc) for da in range(5) for dc in range(-4, 5)
             if (da > 0 or dc > 0) and da*da+da*dc+dc*dc <= 16]
    assert len(moves) == 30
    keys = PITCH*a+c
    order = np.argsort(keys)
    lookup = keys[order]
    results = []
    if chosen is not None:
        moves = [chosen]
    for da, dc in moves:
        i, j = cells(lookup, order, da, dc)
        expected = mean[band[i], band[j]].sum()
        both = int(np.count_nonzero(hit[i] & hit[j]))
        results.append((float(both-expected), da, dc, len(i), both, float(expected)))
    best = max(results)
    print("Primes and strikes, excess, move, eligible pairs, matches, expectation",
          len(p), int(hit.sum()), best)
    i, j = cells(lookup, order, *best[1:3])
    # Replay the matches without relying on sorted keys.
    points = set(zip(a[hit].tolist(), c[hit].tolist()))
    assert sum((x+best[1], y+best[2]) in points for x, y in points) == best[4]
    return best, i, j, size, mark


def permutation(held, seed=2310):
    best, i, j, size, mark = held
    rng = np.random.default_rng(seed)
    breaks = np.cumsum(size)-size
    flags = np.zeros(size.sum(), dtype=bool)
    values = []
    for _ in range(1024):
        flags.fill(False)
        for start, count, selected in zip(breaks, size, mark, strict=True):
            flags[start+rng.choice(count, selected, replace=False)] = True
        values.append(np.count_nonzero(flags[i] & flags[j]))
    values = np.array(values)
    print("Reassignments, mean, SD, >= observed",
          len(values), values.mean(), values.std(ddof=1), np.count_nonzero(values >= best[4]))
    return values


def run():
    p, b, a, c, hit = locations()
    split = np.searchsorted(p, MID)
    discovery = scan(p[:split], a[:split], c[:split], hit[:split])
    test = scan(p[split:], a[split:], c[split:], hit[split:], discovery[0][1:3])
    shuffled = permutation(test)
    assert discovery[0][1:5] == (4, -1, 3139, 84)
    assert test[0][1:5] == (4, -1, 3060, 56)
    assert round(test[0][-1], 6) == 60.698005
    return p, b, a, c, hit, split, discovery[0], test[0], shuffled


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = process_time()
    run()
    print("CPU seconds", round(process_time()-start, 3))
