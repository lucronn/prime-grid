"""Screen 32 Proth exponent layers using the visualizer and a binary pattern."""
from ctypes import CDLL, c_size_t
from hashlib import sha256
from math import isqrt
from pathlib import Path
from statistics import median
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time

from flint import fmpz
import numpy as np

from grid_companion_powers import viewer_sieve
from grid_proth_rising import STEP, STOP, remaining_mask
from grid_strip_holdout import small_primes
from principal_factorial_screen import remainder_tree
from proth_binary_interval import COUNT, LIMIT, offset
from proth_cm58wraplogarchive import prime_index
from proth_interval_archive import projector
from proth_interval_nodes import interval

HEIGHT = 256
END = STOP + HEIGHT * STEP
PAIRS = Path(__file__).with_suffix(".u32le")
DIGEST = "29ce52d915f54376c362c3821c66435bbd50176b192e60298e175535224a81ee"


def viewer_strip():
    """Extend the increasing-number diagonals past 2^30, reading each prime once."""
    assert STOP % 6 == 4 and STEP % 6 == 0
    data = viewer_sieve(END, f"""
    const step={STEP}, rows={HEIGHT}, out=new Uint8Array(step*rows);
    for (let col=1; col<=step; col+=6) {{
      for (const shift of [0,2]) {{
        const high=last-step+col+shift;
        const line=primeProgression(high,rows,step);
        for (let i=0; i<rows; i++) out[high-i*step-{STOP}-1]=line[i];
      }}
    }}
    process.stdout.write(out);
    """)
    assert len(data) == END - STOP
    q = STOP + 1 + np.flatnonzero(np.frombuffer(data, np.uint8))
    alternate = prime_index(STOP, END, list(small_primes(isqrt(END)))[1:])
    assert np.array_equal(q, alternate) and STOP < q.min() and 3 * END < 2**32
    return q.astype(np.uint64)


def compile_scans(folder):
    lib = Path(folder) / "windows.dylib"
    run(["rtk", "proxy", "clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-dynamiclib",
         str(PAIRS.with_suffix(".cpp")), "-o", str(lib)], check=True)
    native = CDLL(str(lib))
    scans = [native.scalar, native.windows]
    inputs = np.ctypeslib.ndpointer(dtype=np.uint64, ndim=1, flags="C_CONTIGUOUS")
    output = np.ctypeslib.ndpointer(dtype=np.uint32, ndim=1, flags="C_CONTIGUOUS")
    for fn in scans:
        fn.argtypes = [inputs, inputs, c_size_t, output]
        fn.restype = None
    return scans


def reference(q, residues):
    """Calculate all 32 congruences from the original full-Y remainders."""
    flags = np.zeros(q.size, np.uint32)
    r = q - residues
    for t in range(32):
        hit = (r <= LIMIT) & (r % 6 == 5)
        flags[hit] |= np.uint32(1 << t)
        r = (4 * r) % q
    return flags


def controls(scans, q):
    # Force edge labels, misses just outside the interval, and both q classes.
    probe = q[[0, 1, 2, -3, -2, -1]]
    assert set((probe % 6).tolist()) == {1, 5}
    limits = [1, 3, 4, 5, 6, 11, LIMIT - 6, LIMIT - 1, LIMIT, LIMIT + 6]
    tests = [(int(p), (-a * pow(4, -t, int(p))) % int(p))
             for p in probe for t in range(32) for a in limits]
    primes, residues = np.array(tests, dtype=np.uint64).T.copy()
    expected = reference(primes, residues)
    marks = np.empty_like(expected)
    for scan in scans:
        scan(primes, residues, primes.size, marks)
        assert np.array_equal(marks, expected)
    print("Boundary vectors", len(tests))


def benchmark(scans, q, residues, expected):
    elapsed = [[], []]
    marks = np.empty_like(expected)
    for i in range(12):
        for method in (i % 2, 1 - i % 2):
            start = process_time()
            scans[method](q, residues, q.size, marks)
            elapsed[method].append(1000 * (process_time() - start))
            assert np.array_equal(marks, expected)
    direct, fast = map(median, elapsed)
    print("Scalar and window median CPU ms, speed ratio", direct, fast, direct / fast)
    return marks


def decode(flags, q, residues):
    assert not any(np.any(flags & (flags >> d)) for d in (1, 2, 3))
    rows = []
    for t in range(32):
        match = (flags & np.uint32(1 << t)) != 0
        factors = q[match]
        # Exponentiate in two halves to keep products below 64 bits.
        r = (factors - residues[match]) * (1 << t) % factors
        a = r * (1 << t) % factors
        assert np.all((a <= LIMIT) & (a % 6 == 5))
        entries = np.column_stack((t * COUNT + a // 6, factors))
        rows.append(entries)
    records = np.vstack(rows).astype("<u4")
    order = np.lexsort((records[:, 1], records[:, 0]))
    return records[order]


def check_hits(records, q, flags, y):
    keys, factors = records.astype(np.int64).T
    assert all(fmpz(int(p)).is_prime() for p in np.unique(factors))
    assert len(keys) == int(np.bitwise_count(flags).sum())
    print("Divisors by number of hits", np.bincount(np.bitwise_count(flags)).tolist())
    print("All pairs, distinct candidates, distinct after layer 0",
          len(keys), len(np.unique(keys)), len(np.unique(keys[keys >= COUNT])))
    previous = remaining_mask()
    original = np.unique(keys[keys < COUNT])
    new = original[previous[original]]
    print("Original layer, hits, distinct, new, remaining", np.count_nonzero(keys < COUNT),
          len(original), len(new), int(previous.sum()) - len(new))
    best = int(q[np.argmax(np.bitwise_count(flags))])
    labels = keys[factors == best].tolist()
    assert len(labels) == max(np.bitwise_count(flags))
    print("Most used prime and (t,j) pairs", best, [divmod(key, COUNT) for key in labels])
    for key in labels + new[:2].tolist():
        t, j = divmod(key, COUNT)
        p = best if key in labels else int(factors[np.searchsorted(keys, key)])
        assert y % offset(j) == 0
        candidate = 1 + (y // offset(j) << (2 * t))
        assert candidate % 24 == 17 and candidate % p == 0
        print("Direct full division", p, t, j, candidate.bit_length())
    return previous, new


def exclusions():
    data = PAIRS.read_bytes()
    if sha256(data).hexdigest() != DIGEST:
        raise ValueError("Unexpected Proth window divisor table")
    return np.frombuffer(data, dtype="<u4").reshape(-1, 2)


def updated_mask():
    keys = exclusions()[:, 0]
    keep = remaining_mask()
    keep[keys[keys < COUNT]] = False
    return keep


def replay():
    q = viewer_strip()
    print("Viewer strip", STOP, END, len(q))
    with TemporaryDirectory() as folder:
        scans = compile_scans(folder)
        controls(scans, q)
        project = projector(folder)
        start = process_time()
        residues = project(q)
        print("One common reduction CPU s", process_time() - start)
        y = interval()[1]
        independently = remainder_tree(q, y).astype(np.uint64)
        assert np.array_equal(residues, independently) and np.all(residues > 0)
        expected = reference(q, independently)
        marks = benchmark(scans, q, residues, expected)
        start = process_time()
        records = decode(marks, q, residues)
        print("Decoding CPU ms", 1000 * (process_time() - start))
    previous, new = check_hits(records, q, marks, y)
    digest = sha256(records).hexdigest()
    print("SHA", digest)
    if digest != DIGEST:
        raise ValueError("Unexpected Proth window divisor table")
    with TemporaryDirectory(dir=PAIRS.parent) as folder:
        path = Path(folder) / PAIRS.name
        path.write_bytes(records.tobytes())
        path.replace(PAIRS)
    previous[new] = False
    assert np.array_equal(exclusions(), records)
    assert np.array_equal(updated_mask(), previous)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    start = process_time()
    replay()
    print("Python CPU s", process_time() - start)
