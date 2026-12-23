"""Follow the center diagonal of Prime Grid, then extend it in parallel strips."""
from hashlib import sha256
from math import isqrt, lcm
from pathlib import Path
from tempfile import TemporaryDirectory
from time import process_time

from flint import fmpz
import numpy as np

from mersenne_grid_selection import DIGEST, GRID, LAST, WIDTH, pixels
from principal_factorial_screen import cpu, remainder_tree
from proth_binary_interval import LIMIT, offset
from proth_interval_archive import hits, projector, survivors
from proth_interval_nodes import interval

CENTER = WIDTH // 2
STRIDE = WIDTH + 1
STOP = 1 << 30
SPACING = 32
FRESH = Path(__file__).with_suffix(".tsv")
VIEWER_SHA = "b028121dff6eedf67bb73c74da08c1996111f71762fe522877b2d27b1fc48247"
PAIR_SHA = "367c641eb69b372a5ff571c8b7900e6701565d23b1e8a2168cc4a6cd25362612"
MASK_SHA = "e9bf7fc2c47b3e21442544bd815498f12d4dc230c350867a3018745c70f2478d"


def diagonal():
    """Read the upper-left ray once. Its other half has the same numbers."""
    assert sha256(GRID.read_bytes()).hexdigest() == DIGEST
    distances = []
    for start, rows in pixels():
        indices = np.arange(min(CENTER-start, len(rows)))
        distances.extend((CENTER-start-indices[rows[indices, start+indices]]).tolist())
        if start+len(rows) >= CENTER:
            break
    distances.reverse()
    assert sha256(str(distances).encode()).hexdigest() == VIEWER_SHA
    assert distances == [k for k in range(1, CENTER+1) if fmpz(1+STRIDE*k).is_prime()]
    print("Unique center-diagonal primes", len(distances))
    return set(distances)


def scaled(primes, start=1, stop=CENTER+1):
    """Group by exact two-part, using the same odd multiplier within each group."""
    samples = []
    for m in range(15, 15+stop.bit_length(), 2):
        multipliers = [h for h in range(5, ((stop-1) >> (m-15))+1, 6)
                       if h << (m-15) >= start]
        if not multipliers:
            continue
        common = lcm(*multipliers)
        if common % 3 == 2:
            common *= 5
        for h in multipliers:
            k = h << (m-15)
            n = (h << m) + 1
            assert n == 1+STRIDE*k and h < 2**m and (common//h) % 6 == 5
            samples.append((n, h, m, common, k in primes))

    started = process_time()
    proofs = [pow(3, (n-1)//2, n) == n-1 for n, *_ in samples]
    direct = process_time()-started
    assert proofs == [prime for *_, prime in samples]
    started = process_time()
    results = []
    for n, _, m, common, _ in samples:
        r = pow(3, -common, n)
        history = []
        for step in range(m):
            history.append(1+r-n)
            if step+1 < m:
                r = r*r % n
        results.append(history)
    shared = process_time()-started
    for (n, _, m, common, prime), history in zip(samples, results):
        assert history[-1] == 1+pow(3, -(common << (m-1)), n)-n
        assert (history[-1] == 0) == prime
    near = np.asarray([s[-15:] for s in results], dtype=np.int64)
    truth = np.array(proofs)
    print("Scaled labels, primes, CPU s direct and shared", len(truth), truth.sum(), direct, shared)
    for shift in (14, 7, 3, 2, 1, 0):
        diffs = near[:, -1-shift]
        print("Steps before end, (primes, composites) at 1, 3, 6, 10 trits", shift, [
            (int((diffs[truth] % 3**s == 0).sum()), int((diffs[~truth] % 3**s == 0).sum()))
            for s in (1, 3, 6, 10)])
    penultimate = near[:, -2]
    n = np.asarray([s[0] for s in samples])
    early = np.gcd(penultimate+n-2, n) > 1
    assert not early[truth].any()
    stuck = penultimate+n == 2
    before = near[:, -2] % 27 == 0
    after = near[:, -1] % 27 == 0
    totals = (len(samples), truth.sum(), before[truth].sum(), before[~truth].sum(),
              after[truth].sum(), after[~truth].sum())
    if start == 1:
        assert totals == (3636, 558, 25, 154, 558, 136)
        assert int(stuck.sum()) == 462 and int(early.sum()) == 2730
    else:
        assert totals == (3643, 525, 22, 148, 525, 130)
    assert np.array_equal(near[:, -1] % 3**10 == 0, truth)
    assert np.all(near[stuck, -1] == penultimate[stuck])
    print("Before final squaring, 1 throughout modulus, 1 on some divisor",
          stuck.sum(), early.sum())
    return samples, near


def parallel_primes(spacing=SPACING):
    """Sieve 1+spacing*d, allowing offsets before the first complete strip."""
    start = (LAST-1)//spacing + 1
    stop = (STOP-2)//spacing + 1
    assert stop-1 <= LIMIT and spacing & (spacing-1) == 0
    keep = np.ones(stop-start, dtype=bool)
    bound = isqrt(STOP-1)
    base = np.ones(bound+1, dtype=bool)
    for p in range(3, bound+1, 2):
        if base[p]:
            base[p*p::p] = False
            residue = (-pow(spacing, -1, p)-start) % p
            keep[residue::p] = False
    return (1+spacing*(start+np.flatnonzero(keep))).astype(np.uint64)


def fresh_pairs():
    before = survivors()
    q = parallel_primes()
    central = (q-1) % STRIDE == 0
    print("Projected primes, central primes", len(q), central.sum())
    assert len(q) == 1_638_006 and central.sum() == 1583
    assert np.array_equal(q[central], parallel_primes(STRIDE))
    reference = before.sum()/(q.astype(float)-1)
    print("Uniform nonzero residue reference, pair mean and SD",
          reference.sum(), np.sqrt((reference*(1-reference)).sum()))
    with TemporaryDirectory() as folder:
        project = projector(folder)
        found, j = hits(project, q)
    primes = q[found].astype(np.uint32)
    live = before[j]
    print("Central pairs, fresh", central[found].sum(), central[found][live].sum())
    print("All pairs, unique labels, fresh pairs, unique fresh labels",
          len(j), len(np.unique(j)), live.sum(), len(np.unique(j[live])))
    assert all(fmpz(p).is_prime() for p in primes.tolist())
    complete = np.column_stack((j, primes)).astype("<u4")
    complete = complete[np.lexsort((complete[:, 1], complete[:, 0]))]
    assert sha256(complete).hexdigest() == "42017336c50316f5f1c36c5966f933b08dbb98a7c4ef09dae03368dbdc685af3"
    # Compute the full integer once and reduce it modulo the actual divisors.
    _, y = interval()
    assert (remainder_tree(primes, y)+offset(j) == primes).all()
    for i in np.flatnonzero(central[found]):
        assert (1+y//offset(int(j[i]))) % int(primes[i]) == 0
    pairs = complete[before[complete[:, 0]]]
    assert sha256(pairs).hexdigest() == PAIR_SHA
    print("Fresh pairs SHA", sha256(pairs).hexdigest(), "sample", pairs[:5].tolist())
    return pairs


def early_returns(pairs):
    """Check the order at each known factor without building the huge power."""
    steps = (5, 10, 15, 29)
    original = {b: set() for b in steps}
    extended = {b: set() for b in steps}
    for j, q in pairs.tolist():
        d, threes = (q-1)//SPACING, 1
        d //= d & -d
        while d % 3 == 0:
            d //= 3
            threes *= 3
        assert d <= LIMIT and threes <= 3**15
        for b in steps:
            if pow(3, d << b, q) == 1:
                original[b].add(j)
            if pow(3, (d*threes) << b, q) == 1:
                extended[b].add(j)
    assert len(extended[29]) == len(np.unique(pairs[:, 0]))
    for b in steps:
        print("Squarings, unique fresh early returns, original and extended",
              b, len(original[b]), len(extended[b]))


def save(pairs):
    assert sha256(pairs).hexdigest() == PAIR_SHA
    with TemporaryDirectory(dir=FRESH.parent) as folder:
        temp = Path(folder)/FRESH.name
        np.savetxt(temp, pairs, fmt="%d", delimiter="\t",
                   header="index\tprime_divisor", comments="")
        temp.replace(FRESH)


def refined_mask():
    live = survivors()
    pairs = np.loadtxt(FRESH, delimiter="\t", dtype="<u4", skiprows=1, ndmin=2)
    assert sha256(pairs).hexdigest() == PAIR_SHA
    assert live[pairs[:, 0]].all()
    live[pairs[:, 0]] = False
    assert sha256(np.packbits(live, bitorder="little")).hexdigest() == MASK_SHA
    return live


if __name__ == "__main__":
    begin = cpu()
    scaled(diagonal())
    print("Grid and controls, CPU s", cpu()-begin)
    start = cpu()
    pairs = fresh_pairs()
    early_returns(pairs)
    save(pairs)
    print("Remaining", refined_mask().sum())
    print("Projection and check, CPU s", cpu()-start)
    print("Checking the diagonal beyond the image")
    held_out = {int(q-1)//STRIDE for q in parallel_primes(STRIDE)}
    scaled(held_out, CENTER+1, STOP//STRIDE)
