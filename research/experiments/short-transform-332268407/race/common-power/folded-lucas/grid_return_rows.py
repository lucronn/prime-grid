"""Extend the Proth product grid screen and compare fresh bands offline."""

from ctypes import CDLL, c_size_t, c_uint32, c_void_p
from hashlib import sha256
from math import ceil, expm1, gcd, log, log1p, prod
from pathlib import Path
from random import Random
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np
from flint import ctx, fmpz

from grid_return_supply import BLOCKS, M, LAST, YEAR, primes_through, products, sieve
from grid_return_mixed import matching_labels, original_control


# Independent replay needs only the small divisors from grid_return_mixed.
ADDITIONAL = (
    5383768739, 5395281587, 5397352979, 5441983907, 5442465923,
    5444624099, 5470592627, 5481364787, 5486649107, 5491800947,
    5500585523, 5512202387, 5555859059, 5568008723, 5573627747,
    5581823939, 5637605747, 5640304739, 5690341859, 5703561923,
    5725232483, 5788353827, 5854582883, 5928774227, 5929634483,
    5953531523, 5956351043, 5985968579, 5997133907,
)


def axes():
    sign = (5, 7, 11, 13, 17, 19, 41)
    remaining = [x for x in BLOCKS[:13] if x not in sign]
    left = [a for a in products(sign) if a % 3 == 1]
    return left, products(remaining), products(BLOCKS[13:19]), products(BLOCKS[19:])


def compile_join(folder):
    src = Path(__file__).with_suffix(".cpp")
    lib = Path(folder) / "join.so"
    run(["c++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
         "-fPIC", "-shared", str(src), "-o", str(lib)], check=True)
    join = CDLL(str(lib)).strike
    join.argtypes = [c_void_p, c_size_t, c_uint32, c_uint32, c_uint32, c_uint32, c_void_p]
    join.restype = None
    return join


def apply(join, parts, primes, mask):
    a, b, c, e = map(len, parts)
    assert mask.shape == (a * b, c * e // 8)
    assert mask.flags.c_contiguous and mask.dtype == np.uint8
    entries = [v for axis in parts for v in axis]
    start = process_time()
    for offset in range(0, len(primes), 512):
        group = primes[offset:offset + 512]
        residues = np.asarray([[p, -pow(2, -M, p) % p] + [v % p for v in entries]
                               for p in group], dtype=np.uint32)
        join(residues.ctypes.data, len(group), a, b, c, e, mask.ctypes.data)
    return process_time() - start


def verify_transpose(first, second):
    for begin in range(0, len(first), 256):
        block = np.unpackbits(first[begin:begin + 256], axis=1, bitorder="little")
        transposed = np.packbits(block.T, axis=1, bitorder="little")
        assert np.array_equal(transposed, second[:, begin // 8:begin // 8 + 32])


def verify_sample(rows, cols, primes, mask):
    modulus = fmpz(prod(primes))
    shift = pow(fmpz(2), M, modulus)
    rng = Random(332192810)
    for _ in range(1024):
        i = rng.randrange(len(rows))
        j = rng.randrange(len(cols))
        direct = (1 + shift * rows[i] * cols[j]).gcd(modulus) == 1
        assert direct == bool(mask[i, j // 8] & (1 << (j % 8)))


def save_checked_mask(rows, cols, mask):
    # Match the original viewer experiment's independent increasing axes.
    row_index = sorted(range(len(rows)), key=rows.__getitem__)
    col_index = sorted(range(len(cols)), key=cols.__getitem__)
    ordered = np.empty_like(mask)
    for i in range(0, len(rows), 256):
        chunk = np.unpackbits(mask[row_index[i:i + 256]], axis=1, bitorder="little")
        ordered[i:i + 256] = np.packbits(chunk[:, col_index], axis=1, bitorder="little")
    data = ordered.tobytes()
    path = Path(__file__).with_suffix(".bits")
    if path.exists():
        assert path.read_bytes() == data
    else:
        with TemporaryDirectory(dir=path.parent) as folder:
            output = Path(folder) / path.name
            output.write_bytes(data)
            output.replace(path)
    print("Mask bytes and digest", len(data), sha256(data).hexdigest())


def run_grid(join):
    parts = axes()
    rows = [x * y for x in parts[0] for y in parts[1]]
    cols = [x * y for x in parts[2] for y in parts[3]]
    assert sorted(rows) == sorted(x for x in products(BLOCKS[:13]) if x % 3 == 1)
    assert sorted(cols) == sorted(products(BLOCKS[13:]))
    mask = np.full((len(rows), len(cols) // 8), 255, dtype=np.uint8)
    reverse = np.full((len(cols), len(rows) // 8), 255, dtype=np.uint8)
    primes = primes_through(65536)
    early = [p for p in primes if p <= LAST]
    later = [p for p in primes if p > LAST]
    elapsed = apply(join, parts, early[1:], mask)
    # Compare every bit to the earlier arbitrary-precision mask implementation.
    start = process_time()
    reference = sieve(rows, cols, early, [(1 << len(cols)) - 1] * len(rows))
    old_time = process_time() - start
    assert all(int.from_bytes(row, "little") == expected for row, expected in zip(mask, reference))
    counts = np.bitwise_count(mask).sum(axis=1).astype(np.int64)
    assert counts.sum() == 15_251_426
    print("Python vs native CPU seconds at 4096", old_time, elapsed)
    selected = sorted(range(len(rows)), key=lambda i: (-counts[i], rows[i]))[:len(rows) // 10]
    extra = apply(join, parts, later, mask)
    new = np.bitwise_count(mask).sum(axis=1).astype(np.int64)
    assert new.sum() == 11_459_351
    print("Extra CPU seconds, 4096 and 65536 survivors", extra, counts.sum(), new.sum())
    # Invert the opposite axis and use a different table of residue classes.
    apply(join, parts[2:] + parts[:2], primes[1:], reverse)
    verify_transpose(mask, reverse)
    verify_sample(rows, cols, primes, mask)
    others = np.ones(len(rows), dtype=bool)
    others[selected] = False
    for subset in (selected, others):
        before = counts[subset].sum()
        after = new[subset].sum()
        print("Row group, before, after, retention", before, after, after / before)
    print("Reference retention", prod(1 - 1 / p for p in later))

    # Locate each full-size signed-comparison control by its multiplier.
    grid_rows = prod(BLOCKS[:13]) * 5
    witnesses = {d for d, _ in matching_labels(ADDITIONAL)}
    witnesses.add(original_control())
    assert len(witnesses) == 30
    removed = 0
    for d in witnesses:
        a = gcd(d, grid_rows)
        i, j = rows.index(a), cols.index(d // a)
        assert reference[i] >> j & 1
        if mask[i, j // 8] & (1 << (j % 8)):
            removed += 1
            mask[i, j // 8] &= np.uint8(255 ^ (1 << (j % 8)))
    assert removed == 25
    survivors = int(np.bitwise_count(mask).sum())
    assert survivors == 11_459_326
    print("After also removing controls", survivors)
    save_checked_mask(rows, cols, mask)
    rate = 1 / (M * log(2) * prod(1 - 1 / p for p in primes))
    count = ceil(log(0.5) / log1p(-rate))
    print("Heuristic 1 in, chance, count for 50%, seconds per test",
          1 / rate, -expm1(survivors * log1p(-rate)), count, YEAR / count)


if __name__ == "__main__":
    ctx.threads = 1
    with TemporaryDirectory() as folder:
        run_grid(compile_join(folder))
