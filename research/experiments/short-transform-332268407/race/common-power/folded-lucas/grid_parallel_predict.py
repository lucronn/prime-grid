"""Fit a signed diagonal score on one full grid and test on two other grids."""
from collections import Counter
from hashlib import sha256
from math import gcd, prod, sqrt
from pathlib import Path
from subprocess import check_output, run
from tempfile import TemporaryDirectory
from time import process_time

from flint import ctx, fmpz
import numpy as np

from grid_parallel_quotient import COLS, M, ROWS, SIDE
from grid_strip_holdout import small_primes


SPLITS = (46, 64, 82, M)
PROBES = [(swap, a, sign) for swap in (0, 1) for a in range(1 + swap, 9)
          for sign in (1, -1)]
PRIMES = tuple(small_primes(16_411))


def screens():
    """Strike y progressions for all four exponents with one table of row inverses."""
    live = np.ones((len(SPLITS), SIDE, SIDE), dtype=bool)
    for p in PRIMES:
        if p <= 3:
            continue
        inverse = np.array([pow(u, -1, p) if u % p else 0 for u in ROWS])
        inv6 = pow(6, -1, p)
        target = np.array([-pow(2, -m, p) for m in SPLITS])
        start = ((target[:, None] * inverse - COLS[0]) * inv6) % p
        start[:, inverse == 0] = SIDE
        for offset in range(0, SIDE, p):
            split, x = np.nonzero(start < SIDE-offset)
            live[split, x, start[split, x] + offset] = False
    wheel = prod(PRIMES)
    for m, mask in zip(SPLITS, live):
        step = pow(2, m, wheel)
        for index in range(0, SIDE**2, 2053):
            x, y = divmod(index, SIDE)
            assert mask[x, y] == (gcd(1 + step*ROWS[x]*COLS[y], wheel) == 1)
    assert live[-1].sum() == 201647
    return [np.flatnonzero(mask).astype(np.uint32) for mask in live]


def factors(idx):
    x, y = divmod(int(idx), SIDE)
    return ROWS[x], COLS[y]


def scaled_probe(idx, m, swap, a, sign):
    u, v = factors(idx)
    if swap:
        u, v = v, u
    n = 1 + (u*v << m)
    d = 1 + sign * (a*u << (m//2))
    return int(fmpz(d).jacobi(n))


def verify_zero(idx, m, swap, a, sign):
    u, v = factors(idx)
    if swap:
        u, v = v, u
    d = a*a*u + v
    witness = gcd(d, 1 + sign*a*u*pow(2, m//2, d))
    assert 16_411 < witness < 2**35
    assert (1 + u*v*pow(2, m, witness)) % witness == 0
    return witness


def prize_controls(ids, zeros, hits):
    rows = np.asarray(ROWS)[ids // SIDE]
    cols = np.asarray(COLS)[ids % SIDE]
    h = rows * cols
    # Check the full prize zero mask by gcd(D_odd, h + 2^(-m)).
    for j, (swap, a, _) in enumerate(PROBES[::2]):
        u, v = (cols, rows) if swap else (rows, cols)
        denominators, inverse = np.unique(a*a*u + v, return_inverse=True)
        odd = denominators // (denominators & -denominators)
        offsets = np.fromiter((pow(2, -M, int(d)) for d in odd), dtype=np.int64)
        direct = np.gcd(odd[inverse], h + offsets[inverse]) > 1
        assert np.array_equal(direct, (zeros >> (2*j) & 3) != 0)

    witnesses = sorted({hit[-1] for hit in hits})
    assert len(witnesses) == 43 and all(fmpz(p).is_prime() for p in witnesses)
    control = [p for p in small_primes(18000) if p > PRIMES[-1]][:len(witnesses)]
    assert len(control) == len(witnesses)
    rejected = []
    for primes in (witnesses, control):
        mask = np.zeros(len(ids), dtype=bool)
        for p in primes:
            mask |= h % p == -pow(2, -M, p) % p
        wheel = prod(primes)
        step = pow(2, M, wheel)
        check = np.flatnonzero(mask).tolist() + list(range(0, len(ids), 97))
        assert all((gcd(wheel, 1 + int(h[i])*step) > 1) == mask[i] for i in check)
        print("Filter range, rejected, remaining", min(primes), max(primes),
              mask.sum(), len(ids)-mask.sum())
        rejected.append(mask)
    assert np.all(rejected[0][zeros > 0])
    union = rejected[0] | rejected[1]
    print("Union rejected, remaining, SHA256", union.sum(), len(ids)-union.sum(),
          sha256(ids[~union].tobytes()).hexdigest())


def read_signs(program, ids, m):
    raw = check_output(["rtk", "proxy", program, str(m)], input=ids.tobytes())
    masks = np.frombuffer(raw, dtype=np.uint32).reshape(len(ids), 2)
    negatives, zeros = masks.T
    assert not np.any(negatives & zeros)
    assert not np.any((zeros | negatives) >> len(PROBES))
    if m != M:
        for i in range(0, len(ids), 503):
            for b, spec in enumerate(PROBES):
                sign = 0 if int(zeros[i]) >> b & 1 else 1 - 2*(int(negatives[i]) >> b & 1)
                assert sign == scaled_probe(ids[i], m, *spec)

    hits = []
    for i in np.flatnonzero(zeros):
        for b, spec in enumerate(PROBES):
            if int(zeros[i]) >> b & 1:
                witness = verify_zero(ids[i], m, *spec)
                hits.append((int(ids[i]), *spec, witness))
    print("m", m, "screened", len(ids), "zero labels", np.count_nonzero(zeros),
          "zero symbols", len(hits), "unique witness values", len({h[-1] for h in hits}))
    if m == M:
        prize_controls(ids, zeros, hits)
        print("All prize witnesses (flat index, swapped, a, sign, divisor):")
        for hit in hits:
            print(*hit)
        print("Witness counts by slope", Counter(hit[1:3] for hit in hits))

    keep = zeros == 0
    # 30 single signs followed by the 15 paired products on the same diagonals.
    signs = 1 - 2*((negatives[keep, None] >> np.arange(len(PROBES))) & 1).astype(np.int8)
    features = np.column_stack([signs, signs[:, ::2] * signs[:, 1::2]])
    return ids[keep], features


def proth(idx, m):
    u, v = factors(idx)
    h = u*v
    n = 1 + (h << m)
    assert h < 1 << m and n % 24 == 17
    return pow(fmpz(3), h << (m-1), n) == n - 1


def choose(ids, features, weights):
    bins = ids // 256
    score = features @ weights
    order = np.lexsort((ids, -score, bins))
    sizes = np.bincount(bins)
    starts = np.cumsum(sizes) - sizes
    ranks = np.arange(len(ids)) - starts[bins[order]]
    picks = np.zeros(len(ids), dtype=bool)
    picks[order] = ranks < sizes[bins[order]] // 10
    assert picks.sum() == (sizes // 10).sum()
    print("Selection count, SHA256", picks.sum(), sha256(ids[picks].tobytes()).hexdigest())
    return picks


def evaluate(ids, truth, picks, m):
    for idx, target in zip(ids[picks], truth[picks]):
        u, v = factors(idx)
        assert bool(fmpz(1 + (u*v << m)).is_prime()) == target
    bins = ids // 256
    size, available, chosen = [np.bincount(bins, weights=x)
                               for x in (np.ones(len(ids)), truth, picks)]
    size = np.maximum(1, size)
    mean = chosen * available / size
    variance = mean * (size - chosen) * (size - available) / (size * np.maximum(1, size-1))
    hits = truth[picks].sum()
    sigma = sqrt(variance.sum())
    print(f"Eligible {len(ids)} primes {truth.sum()} hits {hits} expected {mean.sum():.3f}"
          f" sd {sigma:.3f} z {(hits-mean.sum())/sigma:.3f} lift {hits/mean.sum():.6f}")


def experiment(program):
    started = process_time()
    grids = screens()
    print(f"CPU for the four screens and checks: {process_time()-started:.3f} s")
    weights = None
    for m, survivors in zip(SPLITS, grids):
        ids, features = read_signs(program, survivors, m)
        if weights is None:
            assert m == 46
            truth = np.fromiter((proth(i, m) for i in ids), dtype=bool, count=len(ids))
            bins = ids // 256
            counts = np.bincount(bins)
            means = np.bincount(bins, weights=truth) / np.maximum(1, counts)
            weights = (truth - means[bins]) @ features
            print("Largest signed training weight (column, value)",
                  np.abs(weights).argmax(), weights[np.abs(weights).argmax()])
        picks = choose(ids, features, weights)
        if m == M:
            continue
        if m != 46:
            truth = np.fromiter((proth(i, m) for i in ids), dtype=bool, count=len(ids))
        evaluate(ids, truth, picks, m)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    with TemporaryDirectory() as directory:
        program = str(Path(directory) / "predict")
        run(["rtk", "proxy", "clang++", "-std=c++17", "-O3", "-mcpu=native",
             "-Wall", "-Wextra", "grid_parallel_predict.cpp", "-o", program], check=True)
        experiment(program)
