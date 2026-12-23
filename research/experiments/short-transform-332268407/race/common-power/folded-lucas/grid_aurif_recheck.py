"""Replay every signed grid strike via FLINT roots and a direct walk of all rows."""

from ctypes import CDLL, c_size_t
from hashlib import sha256
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np
from flint import ctx, fmpz, nmod_poly
from numpy.ctypeslib import ndpointer

from grid_aurif_tower import M, ROWS, WIDTH, first_columns, initial_mask, label


LIMIT = 536_838_145
DIGESTS = {
    1_000_000: "d927499b08a1789f6edd93502dee77804ae0d7f5d2a14b17def57f704c8d0f08",
    5_000_000: "739b05fde31f7e5778a9d1aaf7b9e3ea904f13dae386e89e56991c168e54b500",
    10_000_000: "25d198da0626974819d5e0d73030b5ef209b3dbe4945844a8c09a615c6b1e7bc",
    LIMIT: "bc6e0a779bd34a6b5e800f0d94992d2bbe75410a2a611de65a0d0a326b701735",
}


def records(first_a):
    for q in range(6251, LIMIT + 1, 6250):
        if not fmpz(q).is_prime():
            continue
        roots = sorted(int(root) for root, _ in nmod_poly([1, 5, 15, 25, 25], q).roots())
        assert len(set(roots)) == 4 and all(label(root) % q == 0 for root in roots)
        first = pow(2, M * first_a, q) * pow(5, M * ROWS.start + 312, q) % q
        inverse = pow(2, -M, q)
        # Going down a row raises b by one and decreases a by two or three.
        ratio2 = pow(5, M, q) * inverse**2 % q
        ratio3 = ratio2 * inverse % q
        yield (q, first, inverse, ratio2, ratio3, *roots)


def compile_replay(folder):
    library = Path(folder) / "replay.so"
    source = Path(__file__).with_suffix(".cpp")
    run(["rtk", "proxy", "clang++", "-O3", "-std=c++17", "-fPIC", "-shared",
         "-Wall", "-Wextra", str(source), "-o", str(library)], check=True)
    replay = CDLL(str(library)).replay
    byte_grid = ndpointer(dtype=np.uint8, ndim=2, flags=("C_CONTIGUOUS", "WRITEABLE"))
    byte_vector = ndpointer(dtype=np.uint8, ndim=1, flags="C_CONTIGUOUS")
    records_array = ndpointer(dtype=np.uint32, ndim=2, flags="C_CONTIGUOUS")
    count_array = ndpointer(dtype=np.uint32, ndim=1, flags=("C_CONTIGUOUS", "WRITEABLE"))
    replay.argtypes = [byte_grid, c_size_t, byte_vector, records_array, c_size_t, count_array]
    replay.restype = None
    return replay


def check_grid(replay):
    started = process_time()
    starts = np.fromiter(first_columns(), dtype=np.int64)
    mask = initial_mask(starts)
    assert mask.shape == (len(ROWS), 512) and WIDTH == 512 and M == 625
    drops = starts[:-1] - starts[1:]
    assert np.all((drops == 2) | (drops == 3))
    steps = (drops - 2).astype(np.uint8)
    parameters = np.array(list(records(int(starts[0]))), dtype=np.uint32)
    assert parameters.shape[1] == 9
    print("Setup CPU seconds", round(process_time() - started, 3))
    hits = np.zeros(len(parameters), dtype=np.uint32)
    first = 0
    for limit, expected in DIGESTS.items():
        stop = int(np.searchsorted(parameters[:, 0], limit, side="right"))
        replay(mask, len(ROWS), steps, parameters[first:stop], stop - first, hits[first:stop])
        first = stop
        counts = np.bincount(mask.ravel(), minlength=4).tolist()
        positive = counts[1] + counts[3]
        negative = counts[2] + counts[3]
        digest = sha256(mask).hexdigest()
        print("Limit, primes, striking primes, raw strikes", limit, stop,
              np.count_nonzero(hits[:stop]), hits[:stop].sum())
        print("Mask counts", counts)
        print("Positive, negative, total", positive, negative, positive + negative)
        print("SHA256", digest)
        assert digest == expected
    assert len(hits) == 11_323 and np.count_nonzero(hits) == 9_161
    assert hits.sum() == 14_015_970
    later = np.flatnonzero(parameters[:, 0] > 1_000_000)
    leaders = later[np.argsort(hits[later])[::-1][:6]]
    assert parameters[leaders, 0].tolist() == [
        25918751, 2800001, 2350001, 2950001, 6100001, 66675001
    ]
    assert hits[leaders].tolist() == [513413, 208575, 142004, 113128, 109427, 52555]
    print("Total CPU seconds", round(process_time() - started, 3))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    with TemporaryDirectory() as folder:
        check_grid(compile_replay(folder))
