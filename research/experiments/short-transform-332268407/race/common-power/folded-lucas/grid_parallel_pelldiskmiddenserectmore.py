"""Check the two-exponent screen, packed old mask and certified extra removals."""

import argparse
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np
from flint import ctx, fmpz

from grid_parallel_pelldiskmiddenserectangle import SIDE, A, B, algebraic
from grid_parallel_pelldiskmiddenserectclass import digest
from grid_parallel_pelldiskmiddenserectdeep import clear, diagonal, pack

OLD = "eac089324ff591f6ed2049610bc302d0e3a812d32f13436854cedc7d9b32fe7e"
NEW = "be462e1af006d932d9cf819be53a05e223e6d4790bd954b83b3995118e25722e"
LIMIT = 1 << 24


def start_mask():
    # For 7 and 13, exactly one exponent has to be divisible by three.
    columns = sum(1 << i for i in range(SIDE) if (A + 4 * i) % 3 == 0)
    opposite = (1 << SIDE) - 1 - columns
    rows = [opposite if (B + 4 * j) % 3 == 0 else columns for j in range(SIDE)]
    algebraic(rows)
    return b"".join(row.to_bytes(SIDE // 8, "little") for row in rows)


def read_mask(path):
    data = path.read_bytes()
    size = SIDE // 8
    assert len(data) == SIDE * size
    rows = [
        int.from_bytes(data[i : i + size], "little") for i in range(0, len(data), size)
    ]
    first = sum(row.bit_count() for j, row in enumerate(rows) if (B + 4 * j) % 3)
    total = sum(row.bit_count() for row in rows)
    print(path.name, first, total - first, total, digest(rows))
    return rows


def sample(source, path):
    # Compare a subset of prime incidences with full residue tables from the old pass.
    grid = np.ones((SIDE, SIDE), dtype=bool)
    for row in path.read_text().splitlines():
        p, count = map(int, row.split())
        assert fmpz(p).is_prime()
        grid.fill(True)
        clear(grid, p, False)
        hits = [a & ~b for a, b in zip(source, pack(grid))]
        if p == 142609:
            assert hits == diagonal(source, p, 17826, 73, 6900, 0, 1)
        actual = sum(row.bit_count() for row in hits)
        assert actual == count, (p, actual, count)
        print("Sample divisor and hits", p, count)


def survivors(limit=LIMIT, inverse=False):
    if not 131072 < limit <= LIMIT:
        raise ValueError("Limit must be in (131072, 16777216].")
    ctx.threads = 1
    start = process_time()
    with TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        source = Path(__file__).with_suffix(".cpp")
        program = tmp / "screen"
        run(
            [
                "rtk",
                "proxy",
                "clang++",
                "-std=c++17",
                "-O3",
                "-Wall",
                "-Wextra",
                "-mcpu=native",
                source,
                "-o",
                program,
            ],
            check=True,
        )
        (tmp / "input.bits").write_bytes(start_mask())
        direction = "inverse" if inverse else "forward"
        run(["rtk", "proxy", program, str(limit), direction], cwd=tmp, check=True)
        old = read_mask(tmp / "old.bits")
        assert digest(old) == OLD and sum(r.bit_count() for r in old) == 8_881_216
        new = read_mask(tmp / "new.bits")
        assert all((a & b) == b for a, b in zip(old, new))
        if limit == LIMIT:
            assert digest(new) == NEW and sum(r.bit_count() for r in new) == 6_494_721
        print("Net removed", sum((a ^ b).bit_count() for a, b in zip(old, new)))
        sample(old, tmp / "sample.txt")
    print("Python CPU s", round(process_time() - start, 4))
    return new


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    parser = argparse.ArgumentParser()
    parser.add_argument("--limit", type=int, default=LIMIT)
    parser.add_argument("--inverse", action="store_true")
    args = parser.parse_args()
    survivors(args.limit, args.inverse)
