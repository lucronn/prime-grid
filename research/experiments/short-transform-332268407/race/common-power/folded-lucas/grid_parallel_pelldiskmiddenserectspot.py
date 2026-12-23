"""Validate the deeper trial screen on the fixed upper-left patch."""

from hashlib import sha256
from math import ceil, exp, expm1, fsum, log, log1p
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

import numpy as np
from flint import fmpz

from grid_parallel_pelldiskmiddenserectbalance import NEW, A, B, prime_segments
from grid_parallel_pelldiskmiddenserectbalance import model as baseline
from grid_parallel_pelldiskmiddenserectbalance import survivors as initial
from grid_parallel_pelldiskmiddenserectclass import digest


def prepare(work):
    here = Path(__file__).resolve().parent
    data = (here / "grid_parallel_pelldiskmiddenserectbalance.bits").read_bytes()
    assert sha256(data).hexdigest() == NEW
    (work / "input.bits").write_bytes(data)
    source = (here / "grid_parallel_pelldiskmiddenserectmore.cpp").read_text()
    core, sep, _ = source.partition("int main(")
    assert sep
    (work / "rectcore.hpp").write_text(core)
    run(
        [
            "rtk",
            "proxy",
            "clang++",
            "-O3",
            "-Wall",
            "-Wextra",
            "-std=c++17",
            "-mcpu=native",
            "-I",
            work,
            here / "grid_parallel_pelldiskmiddenserectspot.cpp",
            "-o",
            work / "spot",
        ],
        check=True,
    )


def launch(work, mode):
    run(["rtk", "proxy", work / "spot", mode], cwd=work, check=True)
    raw = (work / (mode + ".txt")).read_bytes()
    print(sha256(raw).hexdigest(), len(raw.splitlines()))
    return raw


WITNESSES = "e48d3fd41cdd0735e273f4d670fb853e665dfe71bb49554bbb410ab42be66296"
FINAL = "83d834c810f68eab90d36bb1f6905a476e0f02fe3635a59f98fbbc62c65aff2d"


def survivors(rebuild=False):
    data = Path(__file__).with_suffix(".txt").read_bytes()
    assert sha256(data).hexdigest() == WITNESSES
    if rebuild:
        with TemporaryDirectory() as temp:
            work = Path(temp)
            prepare(work)
            for mode in ("columns", "rows"):
                assert launch(work, mode) == data
    rows = initial()
    patch = (1 << 70) - 1
    assert sum((r & patch).bit_count() for r in rows[:54]) == 307
    for line in data.splitlines():
        i, j, p = map(int, line.split())
        assert 0 <= i < 70 and 0 <= j < 54 and rows[j] >> i & 1
        assert 1 << 27 < p < 1 << 30 and fmpz(p).is_prime()
        assert (pow(2, A + 4 * i, p) * pow(3, B + 4 * j, p) + 1) % p == 0
        rows[j] ^= 1 << i
    assert sum((r & patch).bit_count() for r in rows[:54]) == 277
    assert sum(r.bit_count() for r in rows) == 5_776_044
    first = sum(r.bit_count() for j, r in enumerate(rows) if (B + 4 * j) % 3)
    assert first == 3_167_894 and digest(rows) == FINAL
    print("Updated branches, digest", first, 5_776_044 - first, digest(rows))
    return rows


def forecast():
    low = baseline()
    parts = []
    eligible = total = 0
    for _, primes in prime_segments(1 << 27, 1 << 30):
        eligible += np.count_nonzero(primes % 6 == 1)
        total += len(primes)
        parts.append(float(-np.log1p(-1.0 / primes).sum()))
    assert total == 46_796_475 and eligible == 23_397_730
    ratio = exp(fsum(parts))
    high = low * ratio
    target = 277 + ceil((log(0.5) - 277 * log1p(-high)) / log1p(-low))
    assert target == 4_788_741
    print(
        "Fresh primes, eligible, modeled patch survivors", total, eligible, 307 / ratio
    )
    print(
        "Rate ratio, upper cutoff rate, chance in 14 tests",
        ratio,
        high,
        -expm1(14 * log1p(-high)),
    )
    print("Modeled tests, allowance", target, 31_557_600 / target)
    for weight in (1, 0.8):
        print(
            "Rate weight and modeled coverage",
            weight,
            -expm1(
                (5_776_044 - 277) * log1p(-weight * low) + 277 * log1p(-weight * high)
            ),
        )


if __name__ == "__main__":
    import argparse

    if not __debug__:
        raise RuntimeError("Enable assertions for this replay")
    parser = argparse.ArgumentParser()
    parser.add_argument("--rebuild", action="store_true")
    survivors(parser.parse_args().rebuild)
    forecast()
