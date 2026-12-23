"""Reproduce the complete grid screen through 2^26 and check the projected rules."""

import argparse
from collections import defaultdict
from math import ceil, exp, expm1, fsum, gcd, isqrt, lcm, log, log1p
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

import numpy as np
from flint import ctx, fmpz

from grid_parallel_pelldiskmiddenserectangle import SIDE, A, B
from grid_parallel_pelldiskmiddenserectceiling import NEW as PREVIOUS
from grid_parallel_pelldiskmiddenserectclass import digest
from grid_parallel_pelldiskmiddenserectdeep import diagonal
from grid_parallel_pelldiskmiddenserectmore import NEW as LOW
from grid_parallel_pelldiskmiddenserectmore import OLD, read_mask, start_mask
from grid_parallel_pelldiskmiddenserectrate import order

NEW = "83a0a530e9bba4083d56a30d6423d8ece009cd67ea423bfdf0ecacce1955090f"


def check_covers(path):
    """Check the entire projected kernel and the 2,3 restrictions independently."""
    lines = path.read_text().splitlines()
    assert len(lines) == 24
    checked = 0
    for line in lines:
        q, w, u, v, blocked = map(int, line.split())
        assert q <= 131072 and fmpz(q).is_prime()
        primes = [int(p) for p, _ in fmpz(q - 1).factor()]
        m = lcm(order(4, q, primes), order(-3, q, primes))
        h = gcd(m, 6)
        assert w == m // h and gcd(w, 6) == gcd(gcd(u, v), w) == 1
        x = [pow(4, h * i, q) for i in range(w)]
        y = [pow(-3, -h * j, q) for j in range(w)]
        kernel = {
            (i, j)
            for i, left in enumerate(x)
            for j, right in enumerate(y)
            if left == right
        }
        assert kernel == {(i * u % w, i * v % w) for i in range(w)}
        checked += w * w
        for i in (1, 3, 5):
            for j in (1, 3, 5):
                if (i % 3 == 0) == (j % 3 == 0):
                    continue
                branch = 1 if i % 3 == 0 else 2
                assert bool(blocked & branch) == (
                    pow(4, i * w, q) == pow(-3, -j * w, q)
                )
    print("Projected residue pairs checked", checked)


def check_band(base, result):
    """Check the largest marginal removal against the original grid equation."""
    p = 23_364_589
    assert fmpz(p).is_prime()
    factors = [int(q) for q, _ in fmpz(p - 1).factor()]
    assert order(16, p, factors) == 34_563 and order(81, p, factors) == 11_521
    hits = diagonal(base, p, 34563, 16915, 16602, 0, 1)
    columns = defaultdict(list)
    for i in range(SIDE):
        columns[pow(2, A + 4 * i, p)].append(i)
    total = 0
    for j in range(SIDE):
        matches = columns[-pow(3, -B - 4 * j, p) % p]
        total += len(matches)
        assert hits[j] == base[j] & sum(1 << i for i in matches)
        assert not hits[j] & result[j]
    live = sum(r.bit_count() for r in hits)
    assert total == 1941 and live == 330
    print("Band prime, raw, live at start", p, total, live)


def survivors(base=None, inverse=False):
    with TemporaryDirectory() as folder:
        tmp = Path(folder)
        prior = Path(__file__).with_name("grid_parallel_pelldiskmiddenserectmore.cpp")
        core, sep, _ = prior.read_text().partition("int main(")
        assert sep
        (tmp / "rectcore.hpp").write_text(core)
        exe = tmp / "screen"
        run(
            [
                "rtk",
                "proxy",
                "clang++",
                "-O3",
                "-std=c++17",
                "-mcpu=native",
                "-Wall",
                "-Wextra",
                "-I",
                tmp,
                Path(__file__).resolve().with_suffix(".cpp"),
                "-o",
                exe,
            ],
            check=True,
        )
        if base is None:
            (tmp / "input.bits").write_bytes(start_mask())
            run(["rtk", "proxy", exe, "build"], cwd=tmp, check=True)
            check_covers(tmp / "covers.txt")
            assert digest(read_mask(tmp / "old.bits")) == OLD
            assert digest(read_mask(tmp / "low.bits")) == LOW
            base = read_mask(tmp / "base.bits")
        else:
            (tmp / "base.bits").write_bytes(
                b"".join(row.to_bytes(SIDE // 8, "little") for row in base)
            )
        assert digest(base) == PREVIOUS
        mode = "inverse" if inverse else "forward"
        run(["rtk", "proxy", exe, mode], cwd=tmp, check=True)
        rows = read_mask(tmp / f"{mode}.bits")
        assert digest(rows) == NEW and sum(r.bit_count() for r in rows) == 5_997_837
        assert all(a & b == b for a, b in zip(base, rows))
        assert sum((a ^ b).bit_count() for a, b in zip(base, rows)) == 439_518
        check_band(base, rows)
        return rows


def model():
    # Sum the logarithms of Mertens products by blocks of odd integers.
    root = 1 << 13
    flags = np.ones(root + 1, dtype=bool)
    flags[:2] = False
    for p in range(2, isqrt(root) + 1):
        if flags[p]:
            flags[p * p :: p] = False
    small = np.flatnonzero(flags)[1:].tolist()
    total = 1
    parts = [log(2)]
    count = 5_997_837
    mid = (A + 2 * (SIDE - 1)) * log(2) + (B + 2 * (SIDE - 1)) * log(3)
    for low in range(0, 1 << 26, 1 << 21):
        flags = np.ones(1 << 20, dtype=bool)
        if not low:
            flags[0] = False
        for p in small:
            first = max(p * p, low + 1 + (-low - 1) % p)
            if first % 2 == 0:
                first += p
            flags[(first - low) // 2 :: p] = False
        primes = low + 1 + 2 * np.flatnonzero(flags)
        total += len(primes)
        parts.append(float(-np.log1p(-1.0 / primes).sum()))
        if low + (1 << 21) == 1 << 24:
            assert total == 1_077_871
            previous = exp(fsum(parts))
    assert total == 3_957_809
    current = exp(fsum(parts))
    expected = 6_494_721 * previous / current
    rate = current / mid
    tests = ceil(log(0.5) / log1p(-rate))
    assert tests == 4_972_941 and SIDE**2 - count == 61_111_027
    print(
        "Old, new multiplier, forecast, relative deviation",
        previous,
        current,
        expected,
        count / expected - 1,
    )
    print(
        "Rate, expected hits, independent chance, 20% lower",
        rate,
        count * rate,
        -expm1(count * log1p(-rate)),
        -expm1(count * log1p(-0.8 * rate)),
    )
    print(
        "Tests to 50%, seconds allowed, model chance in 14 tests",
        tests,
        365.25 * 86400 / tests,
        -expm1(14 * log1p(-rate)),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for this replay")
    parser = argparse.ArgumentParser()
    parser.add_argument("--base", type=Path)
    parser.add_argument("--inverse", action="store_true")
    args = parser.parse_args()
    ctx.threads = 1
    survivors(read_mask(args.base) if args.base else None, args.inverse)
    model()
