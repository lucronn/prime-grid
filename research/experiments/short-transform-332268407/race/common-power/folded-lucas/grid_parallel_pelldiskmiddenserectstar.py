"""Measure overlap on a later sieve and check the 14 complete neighborhoods."""

from gzip import decompress
from math import ceil, exp, expm1, fsum, log, log1p
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

import numpy as np
from flint import fmpz

from grid_parallel_pelldiskmiddenserectangle import SIDE, A, B
from grid_parallel_pelldiskmiddenserectbalance import NEW, prime_segments, read_mask
from grid_parallel_pelldiskmiddenserectcatalog import survivors as prior
from grid_parallel_pelldiskmiddenserectclass import digest
from grid_parallel_pelldiskmiddenserectshear import BASE, COMPLETE, WITNESSES, count

DIRECTIONS = ((15, 0), (0, 15), (24, 24), (-15, 15))
SHIFTS = tuple((s * x, s * y) for x, y in DIRECTIONS for s in (1, -1))
LOW = 1 << 28
HIGH = 1 << 29


def translate(rows, dx, dy):
    """Align each partner with its center, leaving out-of-grid locations empty."""
    for j in range(SIDE):
        partner = rows[j + dy] if 0 <= j + dy < SIDE else 0
        yield partner >> dx if dx >= 0 else partner << -dx


def centers(rows):
    both = rows.copy()
    for dx, dy in SHIFTS:
        both = [a & b for a, b in zip(both, translate(rows, dx, dy), strict=True)]
    points = []
    for j, line in enumerate(both):
        while line:
            points.append(((line & -line).bit_length() - 1, j))
            line &= line - 1
    return points


def check_previous():
    initial = read_mask(BASE)
    assert digest(initial) == NEW
    complete = initial.copy()
    for record in decompress(WITNESSES.read_bytes()).splitlines():
        i, j, _ = map(int, record.split())
        complete[j] &= ~(1 << i)
    assert digest(complete) == COMPLETE
    print(
        "All starts, retained, rate",
        count(initial),
        count(complete),
        count(complete) / count(initial),
    )
    for dx, dy in SHIFTS:
        starts = [
            a & b for a, b in zip(initial, translate(initial, dx, dy), strict=True)
        ]
        kept = sum((a & b).bit_count() for a, b in zip(starts, complete, strict=True))
        print(
            "Offset, starts, retained, rate",
            dx,
            dy,
            count(starts),
            kept,
            kept / count(starts),
        )
    earlier = centers(initial)
    keep = sum(complete[j] >> i & 1 for i, j in earlier)
    assert (len(earlier), keep) == (24, 22)
    print(
        "Full neighborhoods, centers kept, neighborhoods kept",
        len(earlier),
        keep,
        len(centers(complete)),
    )


def selection(rows):
    points = centers(rows)
    cells = {(i + dx, j + dy) for i, j in points for dx, dy in ((0, 0), *SHIFTS)}
    assert len(points) == 14 and len(cells) == 126
    assert all((i >= 70 or j >= 54) and rows[j] >> i & 1 for i, j in cells)
    # Independent pixel check in overlapping strips, without wrapping at the edges.
    mask = np.frombuffer(
        b"".join(r.to_bytes(SIDE // 8, "little") for r in rows), np.uint8
    ).reshape(SIDE, -1)
    found = []
    pad = 24
    for start in range(0, SIDE, 256):
        lo = max(0, start - pad)
        hi = min(SIDE, start + 256 + pad)
        tile = np.pad(np.unpackbits(mask[lo:hi], axis=1, bitorder="little"), pad)
        y0 = start - lo + pad
        result = tile[y0 : y0 + 256, pad : pad + SIDE].copy()
        for dx, dy in SHIFTS:
            result &= tile[y0 + dy : y0 + dy + 256, pad + dx : pad + dx + SIDE]
        found.extend((int(x), int(y) + start) for y, x in np.argwhere(result))
    assert found == points
    print("Centers", points)
    return points, cells


def test_catalog():
    primes = bytearray()
    total = 0
    terms = []
    for _, segment in prime_segments(LOW, HIGH):
        total += len(segment)
        terms.append(float(-np.log1p(-1.0 / segment).sum()))
        primes.extend(segment[segment % 6 == 1].astype(np.uint32).tobytes())
    ratio = exp(fsum(terms))
    assert total == 13_561_907 and len(primes) == 4 * 6_780_428
    assert abs(ratio - RATIO_29) < 1e-13
    print("All primes, eligible, increment", total, len(primes) // 4, ratio)
    return bytes(primes)


def rebuild(points, cells):
    with TemporaryDirectory() as folder:
        program = Path(folder) / "neighborhoods"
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
                Path(__file__).with_suffix(".cpp"),
                "-o",
                program,
            ],
            check=True,
        )

        def scan(mode, raw, a=A):
            header = (f"{a} {B}\n" + "".join(f"{i} {j}\n" for i, j in points)).encode()
            result = run(
                ["rtk", "proxy", program, mode],
                input=header + raw,
                capture_output=True,
                check=True,
            )
            size, seconds = result.stderr.split()
            assert int(size) * 4 == len(raw)
            print(mode, "primes, CPU seconds", int(size), float(seconds))
            return sorted(
                tuple(map(int, line.split())) for line in result.stdout.splitlines()
            )

        # Move one column to obtain small-prime hits on the control panel.
        small = [p for p in range(7, 4096, 6) if fmpz(p).is_prime()]
        reference = sorted(
            (i, j, p)
            for i, j in cells
            for p in small
            if (pow(2, A + 4 + 4 * i, p) * pow(3, B + 4 * j, p) + 1) % p == 0
        )
        print("Small direct matches", len(reference))
        control = np.asarray(small, dtype=np.uint32).tobytes()
        assert (
            reference
            and scan("shared", control, A + 4)
            == scan("direct", control, A + 4)
            == reference
        )
        raw = test_catalog()
        matches = scan("shared", raw)
        assert matches == scan("direct", raw)
        return matches


MATCHES = [
    (97, 6369, 496064167),
    (171, 5539, 385574983),
    (171, 5554, 477763093),
    (5002, 3032, 389537653),
]
FINAL = "f2e4cbb2a562acd187aae4c7e744b3a4a6351923cbf7ee6e88fa32ec57d63da8"
RATE_28 = 1.5010508586315635e-7
RATIO_29 = 1.0357126664131409
RATE_30 = 1.6082664085869586e-7


def survivors(replay=False):
    """Verify the saved divisors, optionally repeating both full neighborhood passes."""
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    rows = prior()
    points, cells = selection(rows)
    if replay:
        assert rebuild(points, cells) == MATCHES
    for i, j, p in MATCHES:
        assert (i, j) in cells and rows[j] >> i & 1
        assert LOW < p < HIGH and fmpz(p).is_prime()
        assert (1 + pow(2, A + 4 * i, p) * pow(3, B + 4 * j, p)) % p == 0
        rows[j] &= ~(1 << i)
    kept = sum(rows[j] >> i & 1 for i, j in points)
    neighbors = sum(rows[j] >> i & 1 for i, j in cells - set(points))
    intact = len(centers(rows))
    assert (kept, neighbors, intact) == (12, 110, 11)
    assert count(rows) == 5_560_598 and digest(rows) == FINAL
    print(
        "Centers, neighbors and intact neighborhoods remaining", kept, neighbors, intact
    )
    print(
        "Surviving, composite, digest", count(rows), SIDE**2 - count(rows), digest(rows)
    )
    return rows


def forecast(population):
    deep = 277
    extra = 126 - len(MATCHES)
    middle = RATE_28 * RATIO_29
    print("Expected survivors and middle rate", 126 / RATIO_29, middle)
    for weight in (1.0, 0.8):
        start = deep * log1p(-weight * RATE_30) + extra * log1p(-weight * middle)
        ordinary = log1p(-weight * RATE_28)
        total = population - deep - extra
        print(
            "Weight, modeled chance over all", weight, -expm1(start + total * ordinary)
        )
        if weight == 1.0:
            needed = ceil((log(0.5) - start) / ordinary)
            tests = deep + extra + needed
            assert tests == 4_617_722
            assert (
                start + needed * ordinary <= log(0.5) < start + (needed - 1) * ordinary
            )
            print("Tests, seconds per test", tests, 31557600 / tests)


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument("--rebuild", action="store_true")
    options = parser.parse_args()
    check_previous()
    forecast(count(survivors(options.rebuild)))
