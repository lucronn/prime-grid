"""Test row and diagonal overlap density against the next grid of possible factors."""
from gzip import GzipFile
from hashlib import sha256
from pathlib import Path
from sys import argv
from tempfile import TemporaryDirectory

from flint import ctx, fmpz
import numpy as np

from grid_record_horizon import kernel
from grid_record_midpoints import BASE, D, DX, DY, LAST, LENGTH, WIDTH, cpu, pairs, runs
from grid_record_neighbor import SHIFTED_P as P, SHIFTED_S as S

SOURCE = Path(__file__).with_name("grid_record_neighbor.csv.gz")
OUTPUT = SOURCE.with_name("grid_record_extension.csv.gz")
STEP = WIDTH + 1
OFFSET = LAST - 1
LIMIT = OFFSET + LAST
RADIUS = 12
C = WIDTH // 2


def read_centers():
    with GzipFile(SOURCE) as data:
        assert data.readline().startswith(b"prime_A,midpoint,prime_B,")
        centers = np.fromiter((int(row.split(b",", 2)[1]) for row in data), dtype="<u4")
    assert sha256(centers).hexdigest() == "07f6bb3f983e0349af8fe4f13979bbe64603122dd9366dcb39ec410ce68d00b5"
    return centers


def density(centers, matches):
    """Score 72 neighbors in three directions before reading new trial results."""
    row, col = divmod(LAST-centers, WIDTH)
    inside = ((row >= DY+3*RADIUS) & (row < C-DY-3*RADIUS)
              & (col >= DX+6*RADIUS) & (col < WIDTH-DX-6*RADIUS))
    positions = np.flatnonzero(inside)
    indices = ((centers[inside].astype(np.int64)-BASE)//6)
    mask = np.zeros(LENGTH, np.uint8)
    mask[(matches-BASE)//6] = 1
    assert mask[indices].all()
    scores = np.zeros((3, len(indices)), np.uint8)
    for line, stride in zip(scores, (6, WIDTH-1, 3*STEP)):
        for j in range(1, RADIUS+1):
            delta = j*(stride//6)
            line += mask[indices-delta] + mask[indices+delta]
    total = scores.sum(axis=0)
    # Break ties by a fixed shuffle independent of the next trial interval.
    order = np.lexsort((np.random.default_rng(32767).permutation(len(indices)), total))
    size = len(order)//4
    print("complete neighborhoods", len(order), "range", int(total.min()), int(total.max()))
    for name, group in (("sparse", order[:size]), ("dense", order[-size:])):
        print(name, len(group), "score range", int(total[group].min()), int(total[group].max()))
    print("top midpoint and scores", int(centers[positions[order[-1]]]), scores[:, order[-1]].tolist())
    return positions[order[:size]], positions[order[-size:]], positions, scores


def next_grid(centers):
    assert OFFSET == C * STEP and OFFSET % 8 == 0 and LIMIT < 2**30
    flags = np.zeros(LENGTH, np.uint8)
    index = (centers-BASE)//6
    flags[index] = 2
    counts = np.zeros(5, np.uint64)
    hits = np.empty((len(centers), 2), np.uint32)
    with TemporaryDirectory() as folder:
        scan = kernel(folder)
        status = scan(flags, LENGTH, BASE, D, P, S, LAST, LIMIT, counts, hits, len(hits))
        if status:
            raise ArithmeticError(f"scan error {status}")
    removed = flags[index] == 0
    records = hits[:int(counts[3])]
    assert np.array_equal(centers[removed], np.sort(records[:, 0]))
    assert counts.tolist() == [26_205_746, 13_101_943, 0, 10_910, 0]
    assert sha256(records).hexdigest() == "e39c289c7f6621a3541575b7dae92cb0b5af06fc76af63f2ff625a5c899f6ae5"
    assert sha256(centers[~removed]).hexdigest() == "4d3130a782765b4cb9aab437d6a8b7bee8355a3a9e3a22b6ba607db4acc8a55b"
    # Independent three-term expansion and primality proof for every rejection.
    for a, q in records:
        a, q = int(a), int(q)
        assert LAST < q <= LIMIT and fmpz(q).is_prime()
        assert (q-OFFSET) % 8 in (1, 7)
        c = pow(2, S+2*P, q) - pow(2, S+P+1, q) + pow(2, S, q)
        assert (c*a*a-1) % q == 0
    print("new primes, eligible, aligned, rejected, last alignment", counts.tolist())
    print("first five", records[:5].tolist(), "digest", sha256(records).hexdigest())
    print("remaining", len(centers)-int(removed.sum()), sha256(centers[~removed]).hexdigest())
    print("runs after", runs(centers[~removed]).tolist())
    return removed, records


def survivors():
    """Recover the latest list from the checked source and the exported differences."""
    centers = read_centers()
    with GzipFile(OUTPUT) as data:
        next(data)
        rejected = np.fromiter((int(line.split(b",", 1)[0]) for line in data), dtype="<u4")
    latest = np.setdiff1d(centers, rejected)
    if sha256(latest).hexdigest() != "4d3130a782765b4cb9aab437d6a8b7bee8355a3a9e3a22b6ba607db4acc8a55b":
        raise ValueError("Unexpected list of surviving midpoints")
    return latest


def report(centers, groups, removed, records):
    sparse, dense, positions, scores = groups
    assert len(positions) == 323_892 and len(sparse) == len(dense) == 80_973
    assert (removed[sparse].sum(), removed[dense].sum()) == (2697, 2704)
    for label, group in (("all", slice(None)), ("sparse", sparse), ("dense", dense)):
        rejected = removed[group]
        print(label, int(rejected.sum()), len(rejected), f"{rejected.mean():.6%} removed")
    for direction, line in zip(("row", "rising", "falling"), scores):
        for active in (False, True):
            mask = (line > 0) == active
            group = removed[positions[mask]]
            print(direction, active, int(group.sum()), len(group), f"{group.mean():.6%} removed")
    rejected = np.flatnonzero(removed[positions])
    totals = scores[:, rejected].sum(axis=0)
    for index in rejected[totals == totals.max()]:
        a = centers[positions[index]]
        q = records[records[:, 0] == a, 1][0]
        print("densest rejection", int(a), int(q), scores[:, index].tolist())


def export(records):
    with GzipFile(filename=str(OUTPUT), mode="wb", compresslevel=4, mtime=0) as data:
        data.write(b"midpoint,first_new_factor,grid_label,x_lower,y_lower\n")
        for a, q in records:
            r = int(q)-OFFSET
            y, x = divmod(LAST-r, WIDTH)
            data.write(f"{a},{q},{r},{2*C-x},{2*C-y}\n".encode())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    ctx.threads = 1
    start = cpu()
    centers = read_centers()
    groups = density(centers, pairs())
    print("CPU seconds before new screen", round(cpu()-start, 3))
    removed, records = next_grid(centers)
    report(centers, groups, removed, records)
    if "--export" in argv:
        export(records)
        assert np.array_equal(survivors(), centers[~removed])
    print("CPU seconds", round(cpu()-start, 3))
