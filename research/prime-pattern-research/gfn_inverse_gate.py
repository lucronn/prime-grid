"""Verify strided high-band masks, Euler residues, warp counts and CPU timings."""

from argparse import ArgumentParser
from hashlib import sha256
from math import gcd
from pathlib import Path
from struct import pack
from subprocess import run
from tempfile import TemporaryDirectory

import gmpy2 as mp
import numpy as np

from gfn_strided_mask import PRIMES, START, STEP, STOP, WIDTH, parts


ROOT = Path(__file__).resolve().parent
SPAN = WIDTH*105
PILOT = (START+37, STOP-SPAN-13, (1 << 54)+(1 << 54)//3+111)
FRESH = ((3 << 50)+8191, (11 << 52)+239, (17 << 55)+257)
DIGESTS = (
    "c23a7e45052f4f2d9e007a9fe9cc3bb4dc5cfa51a975704e6b28605c8ecfff6b",
    "2464275fbe47d74a02721372222577d0c8195a361ea6dfbba2a39d9193f0a7e5",
    "285257bae47d75174ebe72be27b10f20facc415ff6e23b11234c7a83631005fd",
)


def reference():
    source = (ROOT/"gfn_progression_gate.cuh").read_text()
    begin = source.index("bool euler(W k)")
    end = source.index("\n}", begin)+2
    return source[begin:end].replace("bool euler(", "bool reference_euler(")


def build(folder, sanitize):
    path = folder/("audit" if sanitize else "timer")
    (folder/"reference_euler.h").write_text(reference().replace("__clzll", "__builtin_clzll"))
    cmd = ["clang++", "-std=c++17", "-Wall", "-Wextra", "-Werror", "-O3", "-I", folder]
    if sanitize:
        cmd += ["-fsanitize=undefined", "-fno-sanitize-recover=all"]
    run([*cmd, ROOT/"gfn_inverse_gate.cpp", "-o", path], check=True, timeout=25)
    return path


def run_host(binary, operation, data):
    return run([binary, operation], input=data, stdout=-1, check=True, timeout=25).stdout


def packed_masks(binary, wheel, blocks):
    rows = []
    for p in PRIMES:
        if wheel % p == 0:
            continue
        inverse = pow(wheel, -1, p)
        origin = pow(-STEP*wheel, -1, p)
        for i in range(parts(p)):
            split = origin+i*p
            assert split < WIDTH
            rows.append((p, (2**32-1)//p, split | (inverse << 13), parts(p)*p))
    assert all(gcd(1+STEP*k, wheel) == 1 for k, _ in blocks)
    header = pack("<III", wheel, len(blocks), len(rows))
    payload = np.array(rows, dtype="<u4").tobytes()+b"".join(pack("<QI", *b) for b in blocks)
    raw = run_host(binary, "mask", header+payload)
    return np.unpackbits(np.frombuffer(raw, dtype=np.uint8), bitorder="little").reshape(len(blocks), WIDTH)


def flat(first, stride, size):
    """Independent whole progression sieve using the unsplit prime classes."""
    live = bytearray([1])*size
    for p in PRIMES:
        if stride % p == 0:
            assert (1+STEP*first) % p
            continue
        origin = (-(1+STEP*first)*pow(STEP*stride, -1, p)) % p
        if origin < size:
            live[origin::p] = bytes(1+(size-1-origin)//p)
    return np.frombuffer(live, dtype=np.uint8)


def load_stats(blocks, mask, wheel, reverse=False):
    counts = mask.sum(axis=1, dtype=np.int64)
    groups = ((counts+31)//32).sum()
    rounds = ((counts+255)//256).sum()
    original = inverse = 0
    for (first, _), flags in zip(blocks, mask, strict=True):
        indices = np.flatnonzero(flags)
        if reverse:
            indices = indices[np.argsort(-(indices//32), kind="stable")]
        positions = first+wheel*indices
        if not len(positions):
            continue
        bits = first.bit_length()
        assert int(positions.max()).bit_length() == bits
        combined = np.bitwise_or.reduceat(positions, np.arange(0, len(positions), 32))
        # A conditional multiply issues whenever any active lane has a one.
        original += len(combined)*(19+bits-2)+int(np.bitwise_count(combined).sum())
        inverse += len(combined)*(bits+17)
    return tuple(map(int, (counts.sum(), counts.min(), counts.max(), groups, rounds,
                           original, inverse)))


def complete(binary, start, digest=None):
    truth = flat(start, 1, SPAN)
    values = np.flatnonzero(truth).astype("<u8")+start
    fingerprint = sha256(values.tobytes()).hexdigest()
    if digest is not None:
        assert fingerprint == digest
    print("Window and sorted SHA256", start, fingerprint)
    totals = []
    for wheel in (1, 105):
        blocks = [(start+i, WIDTH) for i in range(0, SPAN, WIDTH)]
        if wheel > 1:
            blocks = [(start+i, WIDTH) for i in range(wheel) if gcd(1+STEP*(start+i), wheel) == 1]
        mask = packed_masks(binary, wheel, blocks)
        for (first, length), flags in zip(blocks, mask, strict=True):
            assert np.array_equal(flags, truth[first-start:first-start+wheel*length:wheel])
        assert mask.sum() == len(values)
        stat = load_stats(blocks, mask, wheel)
        rev = load_stats(blocks, mask, wheel, reverse=True)
        assert stat[:5] == rev[:5] and stat[-1] == rev[-1]
        print("Wheel, kept/min/max/groups/rounds/old/new, reversed old", wheel, stat, rev[-2])
        totals.append((*stat, rev[-2]))
    return values, np.array(totals)


def larger(binary):
    for wheel in (15015, 255255):
        offsets = [a for a in range(wheel) if gcd(1+STEP*a, wheel) == 1]
        sample = [offsets[i*(len(offsets)-1)//63] for i in range(64)]
        lengths = (0, 1, 2, 30, 31, 32, 33, 63, 64, 65, 255, 256, 257, 8190, 8191)
        for start in FRESH:
            blocks = [(start+(a-start) % wheel, WIDTH) for a in sample]
            blocks += [(blocks[i][0], length) for i, length in enumerate(lengths)]
            mask = packed_masks(binary, wheel, blocks)
            for (first, size), flags in zip(blocks, mask, strict=True):
                assert np.array_equal(flags[:size], flat(first, wheel, size))
                assert not flags[size:].any()
            stat = load_stats(blocks[:64], mask[:64], wheel)
            print("Sample wheel, start, full-block stats", wheel, start, stat)


def payload(positions):
    return pack("<I", len(positions))+positions.astype("<u8", copy=False).tobytes()


def verify(binary, positions, boundaries=False):
    raw = run_host(binary, "verify", payload(positions))
    result = np.frombuffer(raw, dtype="<u4").reshape(len(positions), 4)
    base = mp.mpz(2)
    expected = np.fromiter((mp.powmod(base, k << 23, 1+STEP*k) == 1
                            for k in map(int, positions)), dtype=np.uint8, count=len(positions))
    assert np.array_equal(result[:, 3], expected)
    if boundaries:
        over = 0
        for k, row in zip(map(int, positions), result, strict=True):
            q = 1+STEP*k
            z = sum(int(row[i]) << (29*i) for i in range(3))
            assert z % q == pow(2, 87-(k << 23), q)
            over += z >= q
        assert expected[-1] and (1+STEP*int(positions[-1])) % 97 == 0
        print("Edges, noncanonical finals and Euler passes", len(positions), over, int(expected.sum()))
    return (int(expected.sum()), len(expected))


def edges():
    values = []
    for bits in range(49, 61):
        for prefix in range(32, 64):
            x = prefix << (bits-6)
            values.extend((x, x+1, x+(1 << (bits-6))-2, x+(1 << (bits-6))-1))
    values.append((1 << 56)-(1 << 16))
    return np.array(values, dtype="<u8")


def benchmark(folder, selected):
    timer = build(folder, False)
    positions = np.concatenate([values[::7] for values in selected])
    raw = run_host(timer, "time", payload(positions))
    elapsed = np.fromstring(raw.decode(), sep=" ").reshape(6, 2)
    assert (elapsed > 0).all()
    old, new = elapsed.sum(axis=0)
    print("Host seconds, ordered pairs", len(positions), elapsed.tolist())
    print("Totals, ns/input, ratio, saving, wins", old, new, old*1e9/(6*len(positions)),
          new*1e9/(6*len(positions)), old/new, 1-new/old, int((elapsed[:, 1]<elapsed[:, 0]).sum()))


def study(folder, timing):
    binary = build(folder, True)
    verify(binary, edges(), True)
    fresh = []
    results = []
    for index, start in enumerate(PILOT+FRESH):
        positions, totals = complete(binary, start, DIGESTS[index] if index < 3 else None)
        passes, count = verify(binary, positions)
        assert 0 < passes < count
        print("Euler passes", passes)
        if index >= 3:
            fresh.append(positions)
        results.append(totals)
    for label, batch in (("pilot", results[:3]), ("fresh", results[3:])):
        old, new = np.sum(batch, axis=0)
        print(label, "groups, rounds, old ascending penalty, fused savings ascending and reversed",
              new[3]/old[3], new[4]/old[4], new[5]/old[5]-1, 1-new[6]/old[5], 1-new[6]/old[7])
    larger(binary)
    if timing:
        benchmark(folder, fresh)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--time", action="store_true")
    args = parser.parse_args()
    with TemporaryDirectory() as tmp:
        study(Path(tmp), args.time)
