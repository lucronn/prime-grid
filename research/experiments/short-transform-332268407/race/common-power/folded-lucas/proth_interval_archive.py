"""Use the upper Prime Grid pixels and a local historical archive on the Proth interval."""
import ctypes
from hashlib import sha256
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np
from flint import fmpz

from mersenne_grid_selection import DIGEST, GRID, LAST, WIDTH, pixels
from principal_factorial_screen import remainder_tree
from proth_binary_interval import COUNT, LIMIT, POWER, odd_lcm
from proth_cm58wraplogarchive import mersenne
from proth_interval_nodes import interval

HERE = Path(__file__)
BITS = HERE.with_suffix(".bits")
ARCHIVE_SHA = "dbe6ff938cbc250927e7014406168fbf0a306813adac3c3abbd18f01b8e5cf7d"
PAIRS_SHA = "f48ec2274f5e695d416de1a92b8cd879c5d10f9d416d652680bbc85f2b17094f"
MASK_SHA = "5dd7fb0c1158a8e56aa31b548b072ca2b1c7632d6d9c6a7667b7bbdaa82e4bb3"


def projector(folder):
    """Compile a local, single-threaded remainder tree and keep L in memory."""
    library = Path(folder) / "remainder.dylib"
    run(["rtk", "proxy", "clang++", "-std=c++17", "-O3", "-Wall", "-Wextra",
         "-dynamiclib", "-isystem", "/opt/homebrew/opt/gmp/include", "-L/opt/homebrew/opt/gmp/lib",
         str(HERE.with_suffix(".cpp")), "-lgmpxx", "-lgmp", "-o", str(library)], check=True)
    native = ctypes.CDLL(str(library)).project
    vector = np.ctypeslib.ndpointer(dtype=np.uint64, ndim=1, flags="C_CONTIGUOUS")
    native.argtypes = [ctypes.c_char_p, ctypes.c_size_t, ctypes.c_ulong,
                       vector, ctypes.c_size_t, vector]
    native.restype = None
    value = odd_lcm(LIMIT)
    while value % 3 == 0:
        value //= 3
    assert value.bit_length() == 72_614_321
    digits = int(value).to_bytes((value.bit_length() + 7) // 8, "little")

    def project(moduli, exponent=POWER):
        moduli = np.ascontiguousarray(moduli, dtype=np.uint64)
        assert 0 < len(moduli) <= 2**24 and moduli.min() >= 3
        result = np.empty_like(moduli)
        native(digits, len(digits), exponent, moduli, len(moduli), result)
        return result

    # Include exact multiples and products sharing factors with their siblings.
    probe = np.arange(3, 350, dtype=np.uint64).repeat(3)
    assert project(probe).tolist() == [
        (int(value % q)**2 * pow(2, POWER, q)) % q for q in probe.tolist()]
    return project


def hits(project, q):
    """q>N leaves only the least positive offset in the progression to check."""
    assert q.min() > LIMIT
    a = q - project(q)
    found = (a <= LIMIT) & (a % 6 == 5)
    return found, ((a[found] - 5) // 6).astype(np.uint32)


def archive(project):
    parts = [(p.astype(np.uint32), q) for p, q in mersenne(LIMIT)]
    p, q = [np.concatenate(x) for x in zip(*parts)]
    assert len(q) == 1_790_584
    found, indices = hits(project, q)
    p, q = p[found], q[found]
    e = project(q - 1, POWER - 1)
    b = [pow(3, int(t), int(r)) for t, r in zip(e, q)]
    y = q - (6 * indices + 5)
    records = np.column_stack((indices, q, p, y, np.asarray(b, dtype=np.uint64)))
    assert sha256(records.astype("<u8")).hexdigest() == ARCHIVE_SHA
    assert all(fmpz(r).is_prime() and pow(2, s, r) == 1
               for s, r in zip(p.tolist(), q.tolist()))
    print("Archive hits, unique, in grid, 3^E=1", len(q), len(np.unique(indices)),
          (q <= LAST).sum(), b.count(1))
    return indices, q


def tiles():
    """Read prime positions only once, above the center and above the prior cutoff."""
    assert sha256(GRID.read_bytes()).hexdigest() == DIGEST
    blocks = []
    for top, rows in pixels():
        first = LAST - top * WIDTH
        positions = np.flatnonzero(rows)
        blocks.append((first - positions[positions < first - LIMIT]).astype(np.uint32))
        finished = first - rows.size <= LIMIT
        if len(blocks) == 12 or finished:
            yield np.concatenate(blocks)
            blocks = []
        if finished:
            return
    raise ValueError("Image ended before the cutoff")


def grid(project):
    stamps = []
    count, previous = 0, LAST + 1
    started = process_time()
    for q in tiles():
        assert previous > q[0] and np.all(q[1:] < q[:-1])
        previous = q[-1]
        found, indices = hits(project, q)
        stamps.append(np.column_stack((indices, q[found])))
        count += len(q)
        print("Grid primes, lowest, matches, CPU seconds", count, previous,
              len(indices), round(process_time() - started, 2))
    assert count == 25_171_283
    return np.vstack(stamps).astype("<u4")


def confirm(pairs, historical):
    """Independent division of the exact 332,192,842-bit Y by all positive moduli."""
    old, archived_q = historical
    outside = archived_q > LAST
    q = np.concatenate((pairs[:, 1], archived_q[outside])).astype(np.int64)
    j = np.concatenate((pairs[:, 0], old[outside])).astype(np.int64)
    assert np.all((j >= 0) & (j < COUNT)) and np.all(q > LIMIT)
    assert all(fmpz(int(prime)).is_prime() for prime in q)
    y = interval()[1]
    assert y.bit_length() == 332_192_842
    assert np.array_equal(remainder_tree(q, y) + 6*j + 5, q)
    print("Direct division checked", len(q), "candidate and prime pairs")


def screen(pairs, historical):
    assert sha256(pairs).hexdigest() == PAIRS_SHA
    indices, q = pairs.T
    old, archived_q = historical
    inside = archived_q <= LAST
    lookup = q[::-1].searchsorted(archived_q[inside])
    assert np.array_equal(q[::-1][lookup], archived_q[inside])
    assert np.array_equal(indices[::-1][lookup], old[inside])
    surviving = np.ones(COUNT, dtype=bool)
    surviving[indices] = False
    remaining = int(surviving.sum())
    print("Grid matches, distinct, remaining", len(pairs), COUNT - remaining, remaining)
    print("Grid excluded j SHA", sha256(np.flatnonzero(~surviving).astype("<u4")).hexdigest())
    surviving[old] = False
    print("Archive extra, combined exclusions, remaining", remaining - surviving.sum(),
          COUNT - surviving.sum(), surviving.sum())
    print("Survival ratio, test-count ratio", surviving.mean(), 1 / surviving.mean())
    mask = np.packbits(surviving, bitorder="little").tobytes()
    assert sha256(mask).hexdigest() == MASK_SHA
    print("Mask SHA", sha256(mask).hexdigest())
    return mask


def survivors():
    """Boolean by zero-based j. A set bit means the candidate needs further testing."""
    data = BITS.read_bytes()
    if sha256(data).hexdigest() != MASK_SHA:
        raise ValueError("Proth interval sieve failed checksum")
    return np.unpackbits(np.frombuffer(data, np.uint8), bitorder="little").astype(bool)


def save(data):
    if sha256(data).hexdigest() != MASK_SHA:
        raise ValueError("Unexpected Proth interval sieve result")
    with TemporaryDirectory(dir=BITS.parent) as folder:
        temp = Path(folder) / BITS.name
        temp.write_bytes(data)
        temp.replace(BITS)


def build():
    with TemporaryDirectory() as folder:
        project = projector(folder)
        historical = archive(project)
        pairs = grid(project)
        confirm(pairs, historical)
        mask = screen(pairs, historical)
        return pairs, mask


if __name__ == "__main__":
    _, data = build()
    save(data)
