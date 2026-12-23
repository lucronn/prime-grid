"""Separate all quadratic labels by removing every possible shared prime."""

from hashlib import sha256
from pathlib import Path
from subprocess import run
from sys import argv
from tempfile import NamedTemporaryFile, TemporaryDirectory
from time import monotonic, process_time

from flint import ctx, fmpz
import numpy as np

from proth_cm58wrapcenter import (
    FIRST, HIGH as LOW, M, N as OLD_N, SIZE, census, mask as prior_mask,
)

HIGH = FIRST+6*(SIZE-1)
N = 11_664_712
MASK_HASH = "7e2e168abebc7b8ae8350eb8fbd2baea5ed3ec284412686dcf9b1d8bca6b3d61"
ARCHIVE = Path(__file__).with_suffix(".bits")


def pairs(live, *, prefix=False, extension=False):
    """Use the norm of the two reduced positive forms to supply all square roots."""
    assert not (prefix and extension)
    assert len(live) == SIZE
    if not extension:
        assert live.count(1) == (N if prefix else OLD_N)
    packed = np.packbits(np.frombuffer(live, dtype=np.uint8), bitorder="little")
    with TemporaryDirectory() as directory:
        binary = Path(directory)/"partition"
        run(["c++", "-O3", "-std=c++17", "-Wall", "-Wextra",
             Path(__file__).with_suffix(".cpp"), "-o", binary], check=True)
        start = monotonic()
        args = [binary]
        if prefix:
            args.append("--prefix")
        if extension:
            args.append("--extension")
        scan = run(args, input=packed.tobytes(), capture_output=True, check=True)
        print("Form scan wall seconds", monotonic()-start)
    counts = tuple(map(int, scan.stderr.split()))
    prime, split, form_one, form_two, raw, hits, paired = counts
    assert form_one+form_two == split
    if prefix or extension:
        assert paired == 0
    else:
        assert (prime, split, raw, hits, paired) == (17_280_143, 8_639_892, 6_133_925, 1_162_297, 58_578)
    print("Primes, split, by form, raw, live pairs, double hits", counts)
    data = np.frombuffer(scan.stdout, dtype=np.uint32).reshape(-1, 2)
    assert len(data) == hits
    return data[np.lexsort((data[:, 1], data[:, 0]))]


def verify(data, live, *, prefix=False, extension=False):
    """Independent modular divisibility of every incidence before any exclusion."""
    primes, indices = data.T
    low, high = (HIGH, 2*HIGH) if prefix else (LOW, HIGH)
    if extension:
        low = 2*HIGH
        high = low+(1 << 23)+2*SIZE
    assert int(primes.min()) > low and int(primes.max()) <= high
    assert np.all(indices < SIZE) and np.all(live[indices] == 1)
    assert np.all((primes[1:] != primes[:-1]) | (indices[1:] > indices[:-1]))
    repeats = np.flatnonzero(primes[1:] == primes[:-1])
    assert len(repeats) == (0 if prefix or extension else 58_578) and np.all(np.diff(repeats) > 1)
    sums = FIRST+3*(indices[repeats]+indices[repeats+1])
    assert np.all(sums % primes[repeats] == 0)
    for start in range(0, len(data), 1 << 16):
        block = data[start:start+(1 << 16)]
        p = block[:, 0].astype(np.uint64)
        s = FIRST+6*block[:, 1].astype(np.uint64)
        residue = np.full_like(p, 2)
        for bit in bin(M)[3:]:
            residue = residue*residue
            if bit == "1":
                residue += residue
            residue %= p
        k = 29*s*s % p
        assert np.all((1+k*residue) % p == 0)
    for p in primes[::997]:
        assert fmpz(int(p)).is_prime()
    if len(repeats):
        print("Primes represented, largest shared, indices", len(primes)-len(repeats),
              int(primes[repeats[-1]]), indices[repeats[-1]:repeats[-1]+2].tolist())
        print("Double hits by multiplier of prime", np.bincount(sums//primes[repeats]).tolist())
    print("Pairs SHA-256", sha256(data.astype("<u4", copy=False)).hexdigest())


def counts(data, live):
    first = data[data[:, 0] < (1 << 26)+(1 << 23)]
    small = np.unique(first[:, 1])
    assert len(first) == 40_202 and len(small) == 40_143
    assert sha256(first.astype("<u4", copy=False)).hexdigest() == (
        "f5aed6051af5fc7e6c31a772f8d6bb26e29d1c6d10338432c556abe82064246c")
    print("First interval ones per bit",
          [int(((small >> j) & 1).sum()) for j in range(26)])
    new = np.unique(data[:, 1])
    assert len(new) == OLD_N-N
    live[new] = 0
    assert int(live.sum()) == N and sha256(live).hexdigest() == MASK_HASH
    print("Fresh, excluded, still live, SHA-256", len(new), SIZE-N, N, MASK_HASH)


def rebuild():
    live = prior_mask()
    data = pairs(live)
    flags = np.frombuffer(live, dtype=np.uint8)
    verify(data, flags)
    counts(data, flags)
    return live


def read_archive(path, digest):
    if path.is_file() and path.stat().st_size == SIZE//8:
        packed = np.fromfile(path, dtype=np.uint8)
        live = bytearray(np.unpackbits(packed, bitorder="little"))
        if sha256(live).hexdigest() == digest:
            return live
    return None


def mask():
    return read_archive(ARCHIVE, MASK_HASH) or rebuild()


def store(live, path=ARCHIVE, digest=MASK_HASH):
    assert sha256(live).hexdigest() == digest
    bits = np.packbits(np.frombuffer(live, dtype=np.uint8), bitorder="little")
    with NamedTemporaryFile(dir=path.parent, delete=False) as temp:
        temp.write(bits.tobytes())
    Path(temp.name).replace(path)


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 160
    begin = process_time()
    live = rebuild()
    census(live)
    if "--mask" in argv:
        store(live)
        assert mask() == live
    print("Parent CPU", process_time()-begin)
