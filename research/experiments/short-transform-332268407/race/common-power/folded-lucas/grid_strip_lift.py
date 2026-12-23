"""Two periodic strips per split prime on the full signed prize grid."""
from ctypes import CDLL, c_int, c_int64, c_uint64
from hashlib import sha256
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time

from flint import ctx, fmpz
import numpy as np

from grid_sphere_order import MASK_SHA256, MIRRORS
from grid_strip_holdout import small_primes
from grid_translate_family import B, COUNTS, E, J, LIMIT, R, lifts, progressions, screen


CUTOFF = (1 << 24)-1
BLOCK = 1 << 20
MIRROR_MASK = "4b52714278057a2c3c62b3827a64121915dcbba4f4c1337e75c22fd538a063de"
TRIAL_MASK = "353a2dca6aeff02af3241bda73a210949d94f93a073ef32510b4c42f1cf18d70"
UNRESOLVED_MASK = "233e916708d725a0181329204a8a755b790939401efaa1a9d1c6deda3b244c75"
# A low-bit square with an additional odd factor is forced zero.
FIRST = np.array([0, 1, 2, 2]*64, np.uint8)
SECOND = np.array([min(2, value >> 2) for value in range(256)], np.uint8)


def compile_native(folder):
    lib = Path(folder)/"bands.so"
    run(["c++", "-O3", "-std=c++17", "-shared", "-fPIC", "-Wall", "-Wextra",
         str(Path(__file__).with_suffix(".cpp")), "-o", str(lib)], check=True)
    native = CDLL(str(lib))
    table = np.ctypeslib.ndpointer(dtype=np.int64, ndim=2, flags="C_CONTIGUOUS")
    flags = np.ctypeslib.ndpointer(dtype=np.uint8, ndim=1, flags="C_CONTIGUOUS")
    native.prepare.argtypes = [table, c_int] + [c_uint64]*5
    native.prepare.restype = None
    native.strike.argtypes = [table, c_int, c_int64, c_int64, flags]
    native.strike.restype = None
    return native


def bands(native):
    split = np.fromiter((p for p in small_primes(CUTOFF)
                         if p > LIMIT and p % 8 in (1, 7)), dtype=np.int64)
    rows = np.empty((len(split), 5), np.int64)
    rows[:, 0] = split
    assert 2*J < (LIMIT+1)**2
    native.prepare(rows, len(rows), LIMIT, CUTOFF, R, B, E)
    # Compare both pairs of roots independently of the sign chosen by Tonelli.
    assert np.all(np.sort(rows[:, 1:3] % split[:, None], axis=1)
                  == np.sort(rows[:, 3:5], axis=1))
    return rows


def valuation(p, j):
    exponent, modulus = 0, p
    while (pow(2, E, modulus) - (1 + j*pow(2, R, modulus))**2) % modulus == 0:
        exponent += 1
        modulus *= p
    return exponent


def square_hits(rows):
    hits = {a: [] for a in COUNTS}
    for side in (1, 2):
        for k in np.flatnonzero(np.abs(rows[:, side]) <= J):
            j, p = int(rows[k, side]), int(rows[k, 0])
            if j % 12 in hits:
                exponent = valuation(p, j)
                assert exponent >= 2
                hits[j % 12].append((j, exponent))
    return hits


def mirror_hits():
    hits = {a: [] for a in COUNTS}
    seen = set()
    for line in MIRRORS.read_text(encoding="ascii").splitlines():
        p, j, prior = map(int, line.split())
        assert j not in seen and -J <= j <= J and prior in (0, 1)
        assert CUTOFF < p < 1 << 53 and fmpz(p).is_prime() and valuation(p, j) == 1
        hits[j % 12].append((j, prior))
        seen.add(j)
    assert len(seen) == 204
    return hits


def extend(native, rows, first, count, squares):
    flags = np.zeros(count, np.uint8)
    native.strike(rows, len(rows), first, count, flags)
    for j, exponent in squares:
        index, rem = divmod(j-first, 12)
        assert not rem and 0 <= index < count
        value = int(flags[index])
        assert value & 1 and value >= 8
        if exponent % 2:
            flags[index] = value | 2
        else:
            # In the independent count remove this even valuation and tag
            # the presence of a square. Every other prime still contributes.
            flags[index] = (value-8) | 4
    return flags


def census(native):
    rows = bands(native)
    squares, mirrors = square_hits(rows), mirror_hits()
    strikes_total = sum(map(len, squares.values()))
    highest = max(v for hits in squares.values() for _, v in hits)
    assert (len(rows), strikes_total, highest) == (535502, 159, 2)
    print("New split primes, square strikes, highest exponent", len(rows), strikes_total, highest)
    layers = list(lifts(R, B))
    previous = sha256()
    old_mirror = sha256()
    trial, unresolved = sha256(), sha256()
    totals = np.zeros((2, 3), np.int64)
    transitions = np.zeros((3, 3), np.int64)
    mirror_changes = np.zeros((2, 3), np.int64)
    for a in sorted(COUNTS):
        first = -J+(J+a) % 12
        count = (J-first)//12+1
        assert first % 12 == a and first < 0
        strikes = extend(native, rows, first, count, squares[a])
        initial = np.zeros(3, np.int64)
        final = np.zeros(3, np.int64)
        events = list(progressions(layers, first))
        for start in range(0, count, BLOCK):
            chunk = strikes[start:start+BLOCK]
            new = FIRST[chunk]
            assert np.array_equal(new, SECOND[chunk])
            raw = screen(start, len(chunk), events)
            old = np.frombuffer(raw, np.uint8)
            initial += np.bincount(old, minlength=3)
            previous.update(np.packbits(old != 2, bitorder="little"))
            current = np.maximum(old, new)
            transitions += np.bincount(3*old+current, minlength=9).reshape(3, 3)
            for j, status in mirrors[a]:
                index = (j-first)//12-start
                if 0 <= index < len(chunk):
                    assert old[index] == status
                    mirror_changes[status, current[index]] += 1
                    old[index] = current[index] = 2
            old_mirror.update(np.packbits(old != 2, bitorder="little"))
            final += np.bincount(current, minlength=3)
            trial.update(np.packbits(current == 0, bitorder="little"))
            unresolved.update(np.packbits(current != 2, bitorder="little"))
        del chunk, strikes
        assert tuple(initial) == COUNTS[a]
        print("Class, square strikes, final clean, square, forced", a, len(squares[a]), *final)
        totals[(a % 4)//2] += final
    assert previous.hexdigest() == MASK_SHA256 and old_mirror.hexdigest() == MIRROR_MASK
    assert int(totals.sum()) == 126_541_688
    assert mirror_changes.tolist() == [[123, 0, 66], [0, 11, 4]]
    assert totals.tolist() == [[7899652, 551790, 54819402], [7898199, 552732, 54819913]]
    assert trial.hexdigest() == TRIAL_MASK and unresolved.hexdigest() == UNRESOLVED_MASK
    print("Old to new cutoff before mirrors", transitions.tolist())
    print("Prior mirror status vs extended sieve", mirror_changes.tolist())
    print("Final by class 1 and 3 modulo 4", totals.tolist())
    print("Totals and unresolved", *totals.sum(axis=0), totals[:, :2].sum())
    print("Trial SHA-256", trial.hexdigest())
    print("Unresolved SHA-256", unresolved.hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    with TemporaryDirectory() as folder:
        native = compile_native(folder)
        start = process_time()
        census(native)
        print("CPU seconds excluding compilation", round(process_time()-start, 3))
