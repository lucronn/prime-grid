"""Compare the 187 selected positions to all other survivors at the same cutoff."""

from hashlib import sha256
from math import prod, sqrt
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from flint import ctx

from grid_return_derivative import EXCLUSIONS, high_valuations
from grid_return_rows import apply, axes, compile_join, verify_sample, verify_transpose
from grid_return_supply import make_grid, primes_through


SCREEN = Path(__file__).with_suffix(".bits")
DIGEST = "e3a3b2d0eb8c50e3f4f1650796f900426b6a5c5dba287dcc024401455604906f"
SURVIVORS = 10_188_143


def extension():
    parts = axes()
    rows = [x * y for x in parts[0] for y in parts[1]]
    cols = [x * y for x in parts[2] for y in parts[3]]
    sorted_rows, sorted_cols = make_grid()
    assert sorted(rows) == sorted_rows and sorted(cols) == sorted_cols
    primes = [p for p in primes_through(2**18) if p > 2**16]
    keep = np.full((len(rows), len(cols) // 8), 255, dtype=np.uint8)
    transposed = np.full((len(cols), len(rows) // 8), 255, dtype=np.uint8)
    with TemporaryDirectory() as folder:
        join = compile_join(folder)
        forward = apply(join, parts, primes, keep)
        reverse = apply(join, parts[2:] + parts[:2], primes, transposed)
    verify_transpose(keep, transposed)
    verify_sample(rows, cols, primes, keep)
    print("Primes, forward and reverse sieve CPU seconds", len(primes), forward, reverse)
    print("Reference fraction removed", 1 - prod(1 - 1 / p for p in primes))

    # Match the sorted axes of the frozen screen, retaining its 25 extra exclusions.
    raw = Path(__file__).with_name("grid_return_rows.bits").read_bytes()
    assert sha256(raw).hexdigest() == "0f9521209c497842bdce1503bc2274722155c32dce13b0026ac8f8a24b184d6b"
    baseline = np.frombuffer(raw, dtype=np.uint8).reshape(keep.shape)
    survivors = baseline.copy()
    row_order = sorted(range(len(rows)), key=rows.__getitem__)
    col_order = sorted(range(len(cols)), key=cols.__getitem__)
    for i in range(0, len(rows), 256):
        chunk = np.unpackbits(keep[row_order[i:i + 256]], axis=1, bitorder="little")
        survivors[i:i + 256] &= np.packbits(chunk[:, col_order], axis=1, bitorder="little")
    return baseline, survivors


def compare():
    selected = high_valuations()
    baseline, survivors = extension()
    removed = {(i, j) for i, j, _ in selected
               if not survivors[i, j // 8] & (1 << (j % 8))}
    assert removed == {(i, j) for i, j, _ in EXCLUSIONS}
    total = int(np.bitwise_count(baseline).sum())
    left = int(np.bitwise_count(survivors).sum())
    assert total == 11_459_326
    lost = total - left
    size = len(selected)
    print("Baseline, removed, remaining", total, lost, left)
    print("Selected and other removal fractions", len(removed) / size,
          (lost - len(removed)) / (total - size))
    rate = lost / total
    mean = size * rate
    sd = sqrt(size * rate * (1 - rate) * (total - size) / (total - 1))
    print("Selected removals, random subset mean, SD, residual in SD",
          len(removed), mean, sd, (len(removed) - mean) / sd)
    assert left == SURVIVORS and sha256(survivors).hexdigest() == DIGEST
    if SCREEN.exists():
        assert SCREEN.read_bytes() == survivors.tobytes()
    else:
        with TemporaryDirectory(dir=SCREEN.parent) as folder:
            output = Path(folder) / SCREEN.name
            output.write_bytes(survivors.tobytes())
            output.replace(SCREEN)
    print("Extended mask SHA-256", DIGEST)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions to validate the screen before saving")
    ctx.threads = 1
    compare()
