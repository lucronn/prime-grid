"""Extend the saved grid screen by matching low and high scale factors."""
from functools import cache
from hashlib import sha256
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from time import perf_counter

import numpy as np
from flint import ctx

from grid_radial_common import scales
from grid_radial_common_density import BATCHES, CAP, LIMIT
from grid_radial_screen import LIMIT as SCREEN, RESIDUES, choose_rows, sieve
from grid_strip_holdout import small_primes


def products(primes):
    """All bounded divisors supported on a particular set of wheel primes."""
    values = [1]
    for p in primes:
        powers = [1]
        while powers[-1]*p <= LIMIT:
            powers.append(powers[-1]*p)
        values = [a*b for a in values for b in powers if a*b <= CAP]
    return sorted(values)


@cache
def initial():
    """Recover the sorted mask, and independently map factor pairs to this order."""
    if sha256(RESIDUES.read_bytes()).hexdigest() != (
            "c425b43e33282274d84e0928453deed1db40864b9619d0fc46dbea219e01a1c0"):
        raise ValueError("Unexpected row residues")
    low = np.array(products([2, 3, 5, 7]), dtype="<u4")
    high = np.array(products(p for p in small_primes(LIMIT) if p > 7), dtype="<u8")
    widths = np.searchsorted(high, CAP//low.astype(np.uint64), side="right")
    pairs = np.concatenate([a*high[:n] for a, n in zip(low, widths, strict=True)])
    order = np.argsort(pairs)
    values = np.array(scales(), dtype="<u8")
    if (len(low), len(high)) != (252, 13163) or not np.array_equal(pairs[order], values):
        raise AssertionError("Factorization disagrees with the saved scale order")
    words = sieve(values, choose_rows())[-1].copy()
    if sha256(words.tobytes()).hexdigest() != (
            "1c273cb8ec1f4417ae2d98b7094529a4c26adc9e357fc45682dac14366fef1f4"):
        raise AssertionError("Saved screen mismatch")
    return low, high, order, words


def extend(trial, coefficients):
    """Return one uint64 per increasing scale for the given new prime residues."""
    if trial.ndim != 1 or trial.dtype != np.int64 or coefficients.dtype != np.int64:
        raise ValueError("Expected int64 prime vector and coefficient table")
    if coefficients.shape != (len(trial), BATCHES):
        raise ValueError("Each prime needs 62 row residues")
    if len(trial):
        if trial[0] <= SCREEN or trial[-1] >= 2**20 or np.any(trial[1:] <= trial[:-1]):
            raise ValueError("Expected increasing primes between 65536 and 2^20")
        if not np.isin(trial, list(small_primes(int(trial[-1])))).all():
            raise ValueError("Composite trial modulus")
        if np.any(coefficients < 0) or np.any(coefficients >= trial[:, None]):
            raise ValueError("Row coefficient outside [0,p)")
    low, high, order, words = initial()
    if not len(trial):
        return words.copy()
    packed = np.empty_like(words)
    packed[order] = words
    header = np.array([len(low), len(high), len(words), BATCHES, len(trial)], dtype="<u4")
    records = np.empty((len(trial), BATCHES+1), dtype="<u4")
    records[:, 0] = trial
    records[:, 1:] = coefficients
    with TemporaryDirectory() as folder:
        exe = Path(folder)/"walk_screen"
        run(["rtk", "proxy", "clang++", "-O3", "-std=c++17",
             str(Path(__file__).with_suffix(".cpp")), "-o", str(exe)], check=True)
        data = b"".join(a.tobytes() for a in (header, low, high, packed, records))
        started = perf_counter()
        raw = run(["rtk", "proxy", str(exe)], input=data, capture_output=True, check=True).stdout
        print("New primes, factor screen wall seconds", len(trial), perf_counter()-started)
    if len(raw) != words.nbytes:
        raise ValueError("Incomplete factor screen result")
    return np.frombuffer(raw, dtype="<u8")[order]


def check():
    """Compare every scale against a direct sieve with collisions and zero rows."""
    trial = np.array([65537, 65539, 65543, 131071, 262139, 1048573], dtype=np.int64)
    rng = np.random.default_rng(859919)
    rows = rng.integers(trial[:, None], size=(len(trial), BATCHES), dtype=np.int64)
    rows[:, 0] = 0
    rows[:, 1:4] = trial[:, None]-1
    rows[1] = 0
    actual = extend(trial, rows)
    values = np.array(scales(), dtype=np.uint64)
    original = initial()[-1]
    expected = original.copy()
    for p, row in zip(trial.tolist(), rows, strict=True):
        keep = np.full(p, (1 << BATCHES)-1, dtype=np.uint64)
        for i, c in enumerate(row.tolist()):
            if c:
                keep[pow(-c, -1, p)] &= np.uint64(((1 << BATCHES)-1) ^ (1 << i))
        expected &= keep[values % p]
    assert np.array_equal(actual, expected) and np.any(actual != original)
    assert np.array_equal(actual & 1, original & 1)
    assert np.array_equal(extend(trial[:0], rows[:0]), original)
    print("Verified masks, removed bits", len(actual), int(np.bitwise_count(actual ^ original).sum()))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    check()
