"""Independent direct powers, reverse sieve, and conditional sign diagnostics."""

from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from math import fsum, prod, sqrt
from pathlib import Path
from struct import pack, unpack_from
from subprocess import run
from sys import byteorder
from tempfile import TemporaryDirectory
from time import perf_counter, process_time

import numpy as np
from flint import fmpz
from gmpy2 import powmod

from gfn_family_square_check import N, check, column_join, eager_geometry, valuation
from gfn_family_square_sample_check import sample
from structure import progression_primes


STEP = 4*N
LOW = 1 << 32
HIGH = 1 << 40
NCOLS = 3000
LIVE_DIGEST = {
    36: "3320bc9924f1eedf433b577606966e0fd5f732264f4e920951e128c86b4a4448",
    40: "f2288d5cdcef42ce67fd417bab2c6c4366c8c3e717a31a633204c0380d32cf3e",
}


def clock(label, start):
    print(label, "CPU, elapsed", round(process_time()-start[0], 6),
          round(perf_counter()-start[1], 6))


def progression():
    primes = [r for r in progression_primes(STEP, HIGH-1) if r > LOW]
    assert primes == [r for r in range(LOW+1, HIGH, STEP) if fmpz(r).is_prime()]
    digest = sha256(np.asarray(primes, dtype="<u8")).hexdigest()
    assert digest == "345c33cd86a604e68d068419832b8795d6b69ec16679f3117f9a8a6ef4b37016"
    print("Progression count, first, last, little-endian uint64 digest",
          len(primes), primes[0], primes[-1], digest)
    return primes


def seed():
    rows, ys = eager_geometry()
    divisors, cuts = column_join(rows, ys)
    live = check(rows, ys, divisors, cuts)
    return rows, ys, live


def direct(xs, ys, live, primes):
    assert byteorder == "little" and len(xs) == 2675 and len(ys) == NCOLS
    cells = b"".join(mask.to_bytes(375, "little") for mask in live)
    matrix = np.frombuffer(cells, np.uint8).reshape(len(xs), 375)
    flags = np.unpackbits(matrix, axis=1, bitorder="little")
    padded = np.pad(flags, ((0, -len(xs) % 64), (0, 0)))
    transposed = np.packbits(padded.T, axis=1, bitorder="little")
    payload = (b"".join(x.to_bytes(16, "little") for x in xs)
               + np.asarray(ys, dtype="<u8").tobytes() + transposed.tobytes()
               + pack("<I", len(primes)) + np.asarray(primes, dtype="<u8").tobytes())
    with TemporaryDirectory(prefix="gfn-square-census-") as work:
        binary = Path(work)/"reverse"
        run(["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-pedantic",
             str(Path(__file__).with_suffix(".cpp")), "-o", str(binary)], check=True)
        return run([str(binary)], check=True, input=payload, stdout=-1).stdout


def snapshot(live, families, start, counts, occupancy, weights, estimates, depth):
    saved = [0, 0]
    for cells, twice in zip(live, families, strict=True):
        saved[0] += (cells & ~twice).bit_count()
        saved[1] += (cells & twice).bit_count()
    digest = sha256(b"".join(mask.to_bytes(375, "little") for mask in live)).hexdigest()
    assert digest == LIVE_DIGEST[depth]
    print("Depth, progression count, SHA-256", depth, len(weights), digest)
    product = prod(1-w/2 for w in weights)
    expected = [fsum(values) for values in estimates]
    for name, indices in (("square", (0,)), ("twice", (1,)), ("total", (0, 1))):
        initial = sum(start[k] for k in indices)
        actual = sum(saved[k] for k in indices)
        strikes = sum(counts[k] for k in indices)
        removed = initial-actual
        repeats = strikes-removed
        multiple = sum(occupancy[k] for k in indices)
        mean = sum(expected[k] for k in indices)
        residual = removed-mean
        scale = sqrt(initial*(fsum(weights)+0.037))
        print(name, "live, removed, strikes, extras, multiply hit",
              actual, removed, strikes, repeats, multiple)
        print("Depth estimate, product estimate, path estimate, excess kills, scale, z",
              *(round(x, 7) for x in (initial*32/depth, initial*product, initial-mean,
                                     residual, scale, residual/scale)))
        assert abs(residual) <= 3*scale, ("Review residual", depth, name)
        assert abs(actual/(initial*product)-1) <= 0.01, ("Review product", depth, name)


def verify(xs, ys, initial, primes, data):
    live = initial.copy()
    odd = sum(1 << j for j, y in enumerate(ys) if valuation(y) % 2)
    full = (1 << NCOLS)-1
    family = [odd if valuation(x) % 2 == 0 else full ^ odd for x in xs]
    twice = sum((row & mask).bit_count() for row, mask in zip(live, family, strict=True))
    start = [sum(map(int.bit_count, live))-twice, twice]
    assert start == [2_497_506, 2_667_347]
    occupancy = [0, 0]
    counts = [0, 0]
    estimates = [[], []]
    weights = []
    seen = bytearray(len(xs)*NCOLS)
    controls = Counter()
    offset = 0
    checkpoints = {}
    for index, r in enumerate(primes):
        squares, mixed, length = unpack_from("<III", data, offset)
        offset += 12
        t = (r-1)//STEP
        weights.append(1/t)
        estimates[0].append(squares/t)
        estimates[1].append(mixed/t)
        hits = np.frombuffer(data, dtype="<u4", count=length, offset=offset)
        offset += 4*length
        # Verify every reported hit individually, including repeated strikes.
        for code in hits.tolist():
            i, j = divmod(code, NCOLS)
            bit = 1 << j
            assert initial[i] & bit and powmod(xs[i]*ys[j], N, r) == r-1
            kind = int(bool(family[i] & bit))
            counts[kind] += 1
            if seen[code] == 1:
                occupancy[kind] += 1
            seen[code] += 1
            live[i] &= ~bit
        # Compare a direct probe selected before consulting this prime's hit list.
        i = index % len(xs)
        shift = (193*index+73) % NCOLS
        j = shift+valuation(initial[i] >> shift) if initial[i] >> shift else valuation(initial[i])
        probe = pow(xs[i]*ys[j], N, r) == r-1
        assert probe == (i*NCOLS+j in hits)
        controls[probe] += 1
        depth = 36 if r < 1 << 36 else 40
        if index+1 == len(primes) or primes[index+1] >= 1 << depth:
            snapshot(live, family, start, counts, occupancy, weights, estimates, depth)
            checkpoints[depth] = live.copy()
    assert set(checkpoints) == {36, 40}
    # The final column masks must also equal the row-wise subtraction replay.
    final = np.frombuffer(data, np.uint8, offset=offset).reshape(NCOLS, 336)
    flags = np.unpackbits(final, axis=1, count=len(xs), bitorder="little")
    assert live == [int.from_bytes(row, "little") for row in
                    np.packbits(flags.T, axis=1, bitorder="little")]
    histogram = Counter(seen)
    histogram[0] -= len(seen)-sum(start)
    assert histogram[0] == sum(map(int.bit_count, live))
    assert sum(k*n for k, n in histogram.items()) == sum(counts)
    print("Direct probes, positive strikes, 32-bit live hit histogram", sorted(controls.items()),
          sum(counts), sorted(histogram.items()))
    return checkpoints


def replay():
    timer = process_time(), perf_counter()
    rows, ys, live = seed()
    primes = progression()
    clock("32-bit geometry, masks and progression", timer)
    xs = [row[0] for row in rows]
    timer = process_time(), perf_counter()
    data = direct(xs, ys, live, primes)
    clock("Build and join (CPU excludes children)", timer)
    timer = process_time(), perf_counter()
    checkpoints = verify(xs, ys, live, primes, data)
    clock("Independent replay", timer)
    return rows, ys, checkpoints


def sample40():
    rows, ys, checkpoints = replay()
    return sample(rows, ys, checkpoints[40], depth=40)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--sample40", action="store_true", help="Sample from verified 40-bit stock")
    if parser.parse_args().sample40:
        sample40()
    else:
        replay()
