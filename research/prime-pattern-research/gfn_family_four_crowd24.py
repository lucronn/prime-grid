"""Predict released 40-bit survival from the 32/36-bit residue classes."""

from fractions import Fraction as F
from hashlib import sha256
from math import prod, sqrt
from pathlib import Path
from resource import RUSAGE_CHILDREN, RUSAGE_SELF, getrusage
from subprocess import PIPE, run
from sys import byteorder
from tempfile import TemporaryDirectory
from time import perf_counter

import numpy as np

import gfn_family_four_lines as lines
from gfn_family_four_square_lines import strata

SEED = 20261224071
SCORES = ("crowding", "peers")
RECORD = np.dtype([("key", "<u8"), ("initial", "<u4"), ("live", "<u4")])


def clock():
    usage = [getrusage(kind) for kind in (RUSAGE_SELF, RUSAGE_CHILDREN)]
    return sum(r.ru_utime + r.ru_stime for r in usage), perf_counter()


def elapsed(label, start):
    cpu, wall = clock()
    print(label, "CPU and wall", round(cpu-start[0], 6), round(wall-start[1], 6))


def compile_program(source, binary):
    run(["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
         "-isystem", "/opt/homebrew/include", "-L/opt/homebrew/lib",
         source, "-lgmpxx", "-lgmp", "-o", binary], check=True, timeout=30)


def predict(binary, x, y, ks, board, *, damaged=False):
    payload = np.asarray([len(x), len(y), len(ks), *x, *y, *ks], dtype="<u8").tobytes()
    result = run([binary], input=payload+board.tobytes(), stdout=PIPE, stderr=PIPE,
                 check=not damaged, timeout=30)
    if damaged:
        assert result.returncode == 1 and b"a hit survived" in result.stderr
        return
    raw = result.stdout
    offset = 0
    histograms = {}
    for k in ks:
        count = int.from_bytes(raw[offset:offset+8], "little")
        offset += 8
        cells = np.frombuffer(raw, dtype=RECORD, offset=offset, count=count)
        assert 0 < count <= 2*k and np.all(cells["initial"] >= cells["live"])
        histogram = {int(key): (int(m), int(a)) for key, m, a in cells}
        assert len(histogram) == count
        histograms[k] = histogram
        offset += RECORD.itemsize*count
    scores = np.frombuffer(raw, dtype="<i8", offset=offset).reshape(-1, 2)
    assert len(scores) == np.count_nonzero(board == 2)
    return histograms, scores


def check_small(binary, x, y, ks):
    # No scaled products, no factorization into separate modular powers.
    values = [int(i)*int(j) for i in x for j in y]
    classes = {}
    hit = set()
    for k in ks:
        q = 1+(k << 24)
        keys = [pow(4*z**4, 1 << 21, q) for z in values]
        classes[k] = keys
        hit.update(i for i, key in enumerate(keys) if key == q-1)
    board = np.asarray([0 if i % 11 == 0 else 1 if i in hit or i % 7 == 0 else 2
                        for i in range(len(values))], dtype=np.uint8)
    tables, actual = predict(binary, x, y, ks, board)
    n = int(np.count_nonzero(board))
    centers = np.flatnonzero(board == 2)
    expected = np.zeros_like(actual)
    for k, keys in classes.items():
        table = {}
        for key, label in zip(keys, board, strict=True):
            if label:
                m, a = table.get(key, (0, 0))
                table[key] = m+1, a+int(label == 2)
        assert tables[k] == table
        for index, center in enumerate(centers):
            m, a = table[keys[center]]
            expected[index, 0] += 2*k*(m-1)
            expected[index, 1] += 2*k*((a-1)*(n-1)-(m-1)*(len(centers)-1))
    assert np.array_equal(actual, expected)
    board[min(hit)] = 2
    predict(binary, x, y, ks, board, damaged=True)
    print("Direct control cells, centers, injected failure", len(values), len(centers), 1)


def direct(binary, x, y, ks):
    data = " ".join(map(str, [*x, *y, *ks])).encode()
    raw = run([binary], input=data, stdout=PIPE, check=True, timeout=45).stdout
    records = np.frombuffer(raw, dtype="<u4").reshape(-1, 3)
    assert np.isin(records[:, 0], ks).all()
    assert records[:, 1].max() < len(x) and records[:, 2].max() < len(y)
    return records


def panel(tables, x, y, board, direct_hits):
    """Count-compatible classes and bound distinct stock variance on a common pool."""
    n = np.count_nonzero(board)
    live = np.count_nonzero(board == 2)
    pmin = prod(F(k-1, k) for k in tables)
    total = independent = variance = upper = 0
    collision = random_pairs = 0
    removed = np.zeros_like(board, dtype=bool)
    print("k, compatible mass, min and max, actual, mean, variance, independent")
    for k, table in tables.items():
        q = 1+(k << 24)
        assert sum(m for m, _ in table.values()) == n
        assert sum(a for _, a in table.values()) == live
        assert all(0 < key < q and pow(key, 2*k, q) == 1 for key in table)
        target_sign = q-1 if k % 2 else 1
        compatible = [m for key, (m, _) in table.items() if pow(key, k, q) == target_sign]
        assert len(compatible) <= k
        compatible.extend([0]*(k-len(compatible)))
        m0, a0 = table.get(q-1, (0, 0))
        rows, cols = direct_hits[direct_hits[:, 0] == k, 1:].T
        selected = board[rows, cols] > 0
        assert a0 == 0 and m0 == selected.sum()
        assert np.all(board[rows[selected], cols[selected]] == 1)
        removed[rows[selected], cols[selected]] = True
        for i, j in zip(rows[::257], cols[::257], strict=True):
            assert pow(4*(int(x[i])*int(y[j]))**4, 1 << 21, q) == q-1

        mass = sum(compatible)
        squares = sum(m*m for m in compatible)
        mean = F(mass, k)
        var = F(squares, k)-mean**2
        iid = mean*F(k-1, k)
        collision += (squares-mass)//2
        random_pairs += F(mass*(mass-1), 2*k)
        variance += var
        independent += iid
        total += mean
        delta = 1-pmin*F(k, k-1)
        # Upper bound for half the sum of projection and Efron-Stein terms.
        def bound(t):
            penalty = sum(m*max(0, 4*t-(3-delta)*m) for m in compatible)
            return var+(mean-t)**2+delta*penalty/(2*k)

        upper += min(bound((1-delta)*mean), bound((3-delta)*mean/(3+delta)))
        print(k, mass, min(compatible), max(compatible), m0,
              *[round(float(v), 4) for v in (mean, var, iid)])
    hits = sum(table.get(k << 24, (0, 0))[0] for k, table in tables.items())
    print("Pairs and uniform conditional baseline", collision, float(random_pairs))
    print("Panel strikes, distinct, mean, variance, iid, ratio",
          hits, removed.sum(), float(total), float(variance),
          float(independent), float(variance/independent))
    print("Distinct stock variance upper, SD upper", float(upper), sqrt(upper))


def rankings(live, cells, board, scores):
    start = clock()
    # C++ writes scores in row-major live order, while live is sorted by z.
    offsets = np.cumsum(board.ravel() == 2, dtype=np.int32)[cells]-1
    assert np.array_equal(np.flatnonzero(board.ravel() == 2)[offsets], cells)
    labels, group = np.unique(strata(live), return_inverse=True)
    group = group.astype(np.int32)
    members = np.argsort(group, kind="stable").astype(np.int32)
    parts = np.split(members, np.cumsum(np.bincount(group))[:-1])
    rng = np.random.default_rng(SEED)
    for part in parts:
        rng.shuffle(part)
    predictions = {}
    for name in ("random", *SCORES):
        selected = np.zeros(len(live), dtype=bool)
        if name != "random":
            column = SCORES.index(name)
            values = scores[offsets, column]
            if name == "peers":
                values *= -1
            print(name, "ascending score limits", values.min(), values.max())
        for part in parts:
            order = part if name == "random" else part[np.argsort(values[part], kind="stable")]
            selected[order[:len(order)//2]] = True
        predictions[name] = np.packbits(selected)
    print("Frozen SHA-256", sha256(b"".join(predictions.values())).hexdigest(), flush=True)
    elapsed("Ranking including alignment", start)
    return labels//128, group, predictions


def main(folder):
    start = clock()
    board, cells, live = lines.training()
    x, y = (np.array(list(axis), dtype="<u8") for axis in lines.grid.axes())
    progression = lines.census.progression()
    training = [k for k in progression if 256 <= k < 4096]
    assert len(training) == 289
    ks = [training[j*(len(training)-1)//15] for j in range(16)]
    elapsed("Replay public training and axes", start)

    binary, reference = folder/"crowd", folder/"direct"
    start = clock()
    compile_program(Path(__file__).with_suffix(".cpp"), binary)
    elapsed("Build prediction helper", start)
    start = clock()
    compile_program(Path(lines.census.__file__).with_suffix(".cpp"), reference)
    elapsed("Build direct screen", start)
    check_small(binary, x[:64], y[:64], ks)
    start = clock()
    tables, scores = predict(binary, x, y, ks, board)
    elapsed("16-gate features including I/O", start)
    forecasts = rankings(live, cells, board, scores)
    del scores, cells
    start = clock()
    panel(tables, x, y, board, direct(reference, x, y, ks))
    elapsed("Panel audit", start)
    del board, tables

    start = clock()
    next_ks = [k for k in progression if 4096 <= k < 65536]
    hits = direct(reference, x, y, next_ks)
    keep = np.ones(len(live), dtype=bool)
    keep[lines.census.positions(hits, x, y, live)] = False
    survivors = live[keep]
    elapsed("Direct new screen and deduplication", start)
    assert sha256(survivors).hexdigest() == lines.REFERENCE[40][2]
    print("Public endpoint verified, gates, raw hits, survivors",
          len(next_ks), len(hits), len(survivors))
    path = folder/"live.bin"
    survivors.tofile(path)
    del survivors, hits, keep
    lines.assess(path, live, *forecasts, {})


if __name__ == "__main__":
    if not __debug__ or byteorder != "little":
        raise RuntimeError("Run with assertions on a little-endian host")
    with TemporaryDirectory(prefix="crowd24-") as work:
        main(Path(work))
