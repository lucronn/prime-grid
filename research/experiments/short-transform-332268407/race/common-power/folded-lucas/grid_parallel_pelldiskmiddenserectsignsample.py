"""Pair opposite cubic signs and verify their common sieve."""

import argparse
import resource
from hashlib import sha256
from math import expm1, gcd, log, prod
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz
from gmpy2 import is_prime, powmod

D = 3**14
STEP = 6 * D
LIMIT = 2**44


def grid():
    primes = [i for i in range(3, 2000, 2) if fmpz(i).is_prime()]
    # Construct each odd smooth column once in increasing prime order.
    columns = {1: ()}
    for p in primes:
        if p >= 193:
            break
        for v, parts in list(columns.items()):
            w = v * p
            while w < 50000:
                parts = (*parts, p)
                columns[w] = parts
                w *= p
    columns = {v: (3, *columns[v]) for v in sorted(columns) if v >= 35000}
    rows = {
        a * b: (a, b)
        for a in primes
        if a >= 193
        for b in primes
        if a < b and 270760 <= a * b <= 380000
    }
    return columns, {q: rows[q] for q in sorted(rows)}


def trial():
    items = [
        STEP * k + 1
        for k in range(1, LIMIT // STEP + 1)
        if fmpz(STEP * k + 1).is_prime()
    ]
    assert len(items) == 61861
    return items


def request(cols, rows, primes):
    bases = sorted({p for value in [*cols.values(), *rows.values()] for p in value})
    slots = {(p,): i for i, p in enumerate(bases)}
    pairs = []

    def node(factors):
        if factors in slots:
            return slots[factors]
        left = node(factors[:-1])
        right = node(factors[-1:])
        slots[factors] = len(slots)
        pairs.append((left, right))
        return slots[factors]

    ci = [node(factors) for factors in cols.values()]
    ri = [node(factors) for factors in rows.values()]

    def line(items):
        return str(len(items)) + " " + " ".join(map(str, items)) + "\n"

    return (
        line(bases)
        + str(len(pairs))
        + "\n"
        + "".join(f"{i} {j}\n" for i, j in pairs)
        + line(ci)
        + line(ri)
        + line(primes)
    )


def rebuild(cols, rows, primes):
    source = Path(__file__).with_suffix(".cpp")
    with TemporaryDirectory() as temp:
        program = Path(temp) / "pairs"
        run(
            [
                "rtk",
                "proxy",
                "clang++",
                "-std=c++20",
                "-O3",
                "-mcpu=native",
                "-Wall",
                "-Wextra",
                "-Werror",
                str(source),
                "-o",
                str(program),
            ],
            check=True,
        )
        result = run(
            ["rtk", "proxy", str(program)],
            input=request(cols, rows, primes).encode(),
            capture_output=True,
            check=False,
        )
        print(result.stderr.decode())
        result.check_returncode()
    return result.stdout


def pack(raw):
    fields = np.frombuffer(raw, dtype=np.uint8)
    assert fields.max() <= 3
    matrix = np.pad(fields, (0, -len(fields) % 4)).reshape(-1, 4)
    return (matrix @ np.array([1, 4, 16, 64], dtype=np.uint8)).tobytes()


PACKED = Path(__file__).with_suffix(".bits")


def read_mask(cols, rows, primes, replay=False):
    data = PACKED.read_bytes()
    assert (
        sha256(data).hexdigest()
        == "bf54372b5bc343ce1d2104173a273d5653163abcf1e1f3b9bf182e833a33ca0e"
    )
    cells = (
        (
            np.frombuffer(data, np.uint8)[:, None]
            >> np.array([0, 2, 4, 6], dtype=np.uint8)
        )
        & 3
    ).ravel()
    raw = cells[: len(rows) * len(cols)].tobytes()
    assert (
        sha256(raw).hexdigest()
        == "dd54ec3f0430c3bfd4c0a5f7703bde350f7c83ecd69ad37f84582f2c1becb6da"
    )
    assert pack(raw) == data
    if replay:
        assert rebuild(cols, rows, primes) == raw
    return raw


def direct(cols, rows, raw, primes):
    # Independent progression, primality routine and direct label powers.
    assert primes == [p for p in range(1 + STEP, LIMIT + 1, STEP) if is_prime(p)]
    width = len(cols)
    seen = []
    for pos in [0, len(raw) - 1, *[i * len(raw) // 9 for i in range(1, 9)]]:
        row, col = divmod(pos, width)
        b = 3 * list(rows)[row] * list(cols)[col]
        alive = 3
        for p in primes:
            x = int(powmod(b, D, p))
            if (x * x + x + 1) % p == 0:
                alive &= 2
            if (x * x - x + 1) % p == 0:
                alive &= 1
        assert raw[pos] == alive
        seen.append(alive)
    print("Direct positions", seen)
    retention = prod(1 - 2 * D / (p - 1) for p in primes)
    print("Local retention and count", retention, 2 * len(raw) * retention)


def requirement(parts, q):
    # Extract three and at most one more prime power from the column.
    p3 = 3 ** parts.count(3)
    residual = prod(parts) // p3
    coefficient = p3 * q
    if coefficient > residual**2:
        return 3
    choices = [
        p
        for p in set(parts)
        if p > 3 and coefficient * p ** (3 * parts.count(p)) > residual**2
    ]
    return max(choices)


def certificate(b, parts, row, d, orientation):
    q = prod(row)
    extra = requirement(parts, q)
    selected = (*row, extra) if extra != 3 else row
    known = prod(p for p in (*parts, *row) if p == 3 or p in selected)
    assert known > (b // known) ** 2
    y = b**d
    u = orientation * y
    n = u * u + u + 1
    p = 3 * prod(selected)
    z = pow(2, (n - 1) // p, n)
    if pow(z, p // 3, n) != u % n:
        return 0
    powers = [pow(z, p // ell, n) - 1 for ell in selected]
    if prod(powers) % n != 0:
        return 1
    for ell in selected:
        for base in range(2, 256):
            w = pow(base, (n - 1) // ell, n)
            if pow(w, ell, n) != 1:
                return 0
            if gcd(w - 1, n) == 1:
                break
        else:
            raise AssertionError("no fallback witness")
    return 2


def reduced(cols, rows):
    from collections import Counter

    counts = Counter(requirement(parts, min(rows)) for parts in cols.values())
    assert counts[3] == 141
    print("Columns satisfying the bound with just row primes and three", counts[3])
    totals = Counter()
    q = min(rows)
    for s, parts in cols.items():
        b = 3 * s * q
        assert prod(parts) == 3 * s
        for d in (3, 9):
            y = b**d
            for epsilon in (1, -1):
                n = y * y + epsilon * y + 1
                prime = bool(fmpz(n).is_prime())
                result = certificate(b, parts, rows[q], d, epsilon)
                assert bool(result) == prime
                totals[result] += 1
    assert totals == {0: 5672, 1: 128, 2: 4}
    print("Controls", totals)


def assess(cols, rows, raw):
    mask = np.frombuffer(raw, np.uint8).reshape(len(rows), len(cols))
    assert np.bincount(mask.ravel()).tolist() == [1255841, 1051312, 1051033, 732183]
    print("Digest", sha256(raw).hexdigest(), "bytes", len(raw))
    print("mask", np.bincount(mask.ravel()))
    vals = np.array(list(rows), dtype=np.int64)[:, None] * np.array(list(cols))
    print("Extrema", vals.min(), vals.max())
    for v, expected in [(int(vals.min()), 100001291), (int(vals.max()), 102889357)]:
        digits = 2 * D * arb(3 * v).log() / arb(10).log()
        assert (
            digits - arb("1e-400") > expected - 1 and digits + arb("1e-400") < expected
        )
        print("endpoint", digits.str(22))
    values = np.concatenate([vals[(mask & 1) > 0], vals[(mask & 2) > 0]])
    values.sort()
    scale = float(arb.const_euler().exp()) * 44 * log(2)
    print("Survivors", len(values))
    rates = scale / (2 * D * np.log(3 * values))
    for weight in [1.0, 0.8]:
        costs = np.cumsum(-np.log1p(-weight * rates))
        i = np.searchsorted(costs, log(2))
        print("Rate, full model", weight, -expm1(-costs[-1]))
        if weight == 1:
            assert i == 2_977_920 and values[i] == 15_884_389_367
            assert costs[i - 1] < log(2) - 1e-8 and costs[i] > log(2) + 1e-8
        else:
            assert i == len(costs)
        if i < len(costs):
            print("Tests, v, crossing", i + 1, values[i], costs[i - 1], costs[i])


def main():
    cols, rows = grid()
    print("Size", len(cols), len(rows))
    primes = trial()
    parser = argparse.ArgumentParser()
    parser.add_argument("--rebuild", action="store_true")
    options = parser.parse_args()
    assert (len(cols), len(rows)) == (1451, 2819)
    assert all(prod(value) == q and q > 270759 for q, value in rows.items())
    assert all(prod(value) == 3 * s and max(value) < 193 for s, value in cols.items())
    raw = read_mask(cols, rows, primes, options.rebuild)
    assess(cols, rows, raw)
    reduced(cols, rows)
    direct(cols, rows, raw, primes)


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (10, 11))
    ctx.prec = 160
    started = process_time()
    main()
    print("Python CPU", process_time() - started)
