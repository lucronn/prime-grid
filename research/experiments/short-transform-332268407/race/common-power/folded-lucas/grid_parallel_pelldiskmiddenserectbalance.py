import hashlib
import subprocess
from math import ceil, exp, expm1, fsum, isqrt, log, log1p
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from flint import fmpz

from grid_parallel_pelldiskmiddenserectwheel import NEW as PRIOR
from grid_parallel_pelldiskmiddenserectwheel import (
    SIDE,
    A,
    B,
    diagonal,
    order,
    read_mask,
)

NEW = "1c9f4141743eb1e55dd722a908a33f988dde5241b5c7d4f7e39c5ff16a7f6dc5"
COUNT = 5_776_074


def compile_screen(work):
    here = Path(__file__).resolve().parent
    for tag, name in [("more", "rectcore"), ("wheel", "rectwheel")]:
        source = (
            here / ("grid_parallel_pelldiskmiddenserect" + tag + ".cpp")
        ).read_text()
        header, sep, _ = source.partition("int main(")
        assert sep
        (work / (name + ".hpp")).write_text(header)
    subprocess.run(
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
            here / "grid_parallel_pelldiskmiddenserectbalance.cpp",
            "-o",
            work / "screen",
        ],
        check=True,
    )


def run_screen(work, mode):
    subprocess.run(["rtk", "proxy", work / "screen", mode], cwd=work, check=True)
    raw = (work / (mode + ".bits")).read_bytes()
    print(
        mode, hashlib.sha256(raw).hexdigest(), int.from_bytes(raw, "little").bit_count()
    )
    return raw


def check_diagonal(old, final):
    p = 76_565_833
    assert fmpz(p).is_prime()
    factors = [int(q) for q, _ in fmpz(p - 1).factor()]
    assert order(16, p, factors) == 9301 and order(81, p, factors) == 27903
    band = diagonal(old, p, 9301, 3139, -884, 1, 3)
    columns = {pow(2, A + 4 * i, p): i for i in range(SIDE)}
    assert len(columns) == SIDE
    total = 0
    for j in range(SIDE):
        i = columns.get(-pow(3, -B - 4 * j, p) % p)
        if i is not None:
            total += 1
            assert (j - 1) % 3 == 0 and i == (3139 - 884 * ((j - 1) // 3)) % 9301
            assert old[j] & (1 << i) == band[j]
        else:
            assert band[j] == 0
        assert not (final[j] & band[j])
    assert total == 2406 and sum(row.bit_count() for row in band) == 287
    print("Strongest diagonal, raw, removed", p, total, 287)


def survivors(rebuild=False):
    path = Path(__file__).resolve()
    source = path.with_name("grid_parallel_pelldiskmiddenserectwheel.bits")
    data = source.read_bytes()
    assert hashlib.sha256(data).hexdigest() == PRIOR
    if rebuild:
        with TemporaryDirectory() as folder:
            work = Path(folder)
            (work / "input.bits").write_bytes(data)
            compile_screen(work)
            result = run_screen(work, "balance")
            assert hashlib.sha256(result).hexdigest() == NEW
            assert run_screen(work, "reference") == result
            if path.with_suffix(".bits").exists():
                assert result == path.with_suffix(".bits").read_bytes()
            else:
                path.with_suffix(".bits").write_bytes(result)
    result = path.with_suffix(".bits").read_bytes()
    assert hashlib.sha256(result).hexdigest() == NEW
    old = read_mask(source)
    final = read_mask(path.with_suffix(".bits"))
    assert sum(row.bit_count() for row in final) == COUNT
    assert all(left & right == right for left, right in zip(old, final))
    assert sum((left ^ right).bit_count() for left, right in zip(old, final)) == 221763
    assert (
        sum(row.bit_count() for j, row in enumerate(final) if (B + 4 * j) % 3)
        == 3_167_910
    )
    check_diagonal(old, final)
    return final


def prime_segments(start, limit):
    """Yield odd primes on [start, limit) in aligned blocks."""
    block = 1 << 21
    assert start % block == limit % block == 0
    root = isqrt(limit)
    flags = np.ones(root + 1, dtype=bool)
    flags[:2] = False
    for p in range(2, isqrt(root) + 1):
        if flags[p]:
            flags[p * p :: p] = False
    small = np.flatnonzero(flags)[1:].tolist()
    for low in range(start, limit, block):
        flags = np.ones(block // 2, dtype=bool)
        if low == 0:
            flags[0] = False
        for p in small:
            first = max(p * p, low + 1 + (-low - 1) % p)
            if first % 2 == 0:
                first += p
            flags[(first - low) // 2 :: p] = False
        yield low + block, low + 1 + 2 * np.flatnonzero(flags)


def model():
    terms = [log(2)]
    total = 1
    for end, primes in prime_segments(0, 1 << 27):
        terms.append(float(-np.log1p(-1.0 / primes).sum()))
        total += len(primes)
        if end == 1 << 26:
            prior = exp(fsum(terms))
            assert total == 3_957_809
    assert total == 7_603_553
    mid = (A + 2 * (SIDE - 1)) * log(2) + (B + 2 * (SIDE - 1)) * log(3)
    multiplier = exp(fsum(terms))
    rate = multiplier / mid
    tests = ceil(log(0.5) / log1p(-rate))
    assert tests == 4_788_772
    print(
        "Primes through 2^27, old and new multiplier, predicted survivors",
        total,
        prior,
        multiplier,
        5_997_837 * prior / multiplier,
    )
    print(
        "Rate, mean, modeled chance, lower by 20%",
        rate,
        COUNT * rate,
        -expm1(COUNT * log1p(-rate)),
        -expm1(COUNT * log1p(-0.8 * rate)),
    )
    print(
        "Tests, seconds per test, chance for 14 tests",
        tests,
        365.25 * 86400 / tests,
        -expm1(14 * log1p(-rate)),
    )
    return rate


if __name__ == "__main__":
    import argparse

    if not __debug__:
        raise RuntimeError("Enable assertions for this replay")
    parser = argparse.ArgumentParser()
    parser.add_argument("--rebuild", action="store_true")
    survivors(parser.parse_args().rebuild)
    model()
