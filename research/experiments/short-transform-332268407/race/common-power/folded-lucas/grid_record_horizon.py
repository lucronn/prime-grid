"""Compare the matched and unfiltered centers through the last Prime Grid label."""
from ctypes import CDLL, c_int, c_uint64
from gzip import GzipFile
from hashlib import sha256
from math import gcd, prod
from pathlib import Path
from subprocess import run
from sys import argv
from tempfile import TemporaryDirectory

from flint import ctx, fmpz
import numpy as np

from grid_record_midpoints import (
    BASE, D, DEPTH, DX, FINAL, LAST, RECORD, S, WIDTH, coefficient, cpu, pairs, row_indices,
    runs, screen, small_primes,
)

ANCHOR = 48_128_553_067_848_461_089


def shared_factor(a):
    """Exact gcd(N_a, N_D) when both translated labels belong to the grid."""
    if not D < a <= LAST-D:
        raise ValueError("The two endpoints must fit in the grid")
    return gcd(a*a-D*D, ANCHOR)


def check_anchor(q):
    factors = [7, 17, 23, 31, 41, 47, 71, 151, q]
    assert prod(factors) == ANCHOR and ANCHOR.bit_length() == 66
    for prime in factors:
        residue = (coefficient(prime**2)*D**2-1) % (prime**2)
        assert residue and residue % prime == 0
    assert all(not fmpz(q+shift).is_prime() for shift in (-2*D, 2*D))
    aligned = ANCHOR//q
    added = []
    for sign in (-1, 1):
        for a in range(q+sign*D, FINAL+1, q):
            if a < BASE or (a-BASE) % 6 or shared_factor(a) != q:
                continue
            assert gcd(a*a-D*D, aligned) == 1
            if DX <= (LAST-a) % WIDTH < WIDTH-DX:
                added.append(a)
    assert added == [35_652_549]
    print("additional centers from the ninth prime", added)


def library(folder):
    path = Path(folder) / "horizon.dylib"
    source = Path(__file__).with_suffix(".cpp")
    run(["rtk", "proxy", "clang++", "-std=c++17", "-Wall", "-Wextra", "-O3",
         "-dynamiclib", str(source), "-o", str(path)], check=True)
    return CDLL(str(path))


def kernel(folder):
    scan = library(folder).scan
    scan.argtypes = [np.ctypeslib.ndpointer(dtype=np.uint8, ndim=1, flags="C_CONTIGUOUS"),
                     *([c_uint64]*7), np.ctypeslib.ndpointer(dtype=np.uint64, ndim=1),
                     np.ctypeslib.ndpointer(dtype=np.uint32, ndim=2, flags="C_CONTIGUOUS"),
                     c_uint64]
    scan.restype = c_int
    return scan


def deeper(selected, flags, p, s, residue, start):
    """Extend a shallow screen, returning all matched survivors and first new factors."""
    index = (selected-BASE)//6
    flags[index] = 2
    counts = np.zeros(5, np.uint64)
    hits = np.empty((len(index), 2), np.uint32)
    with TemporaryDirectory() as folder:
        scan = kernel(folder)
        prior = DEPTH
        for limit in (1 << 24, 1 << 26, 1 << 28, LAST):
            status = scan(flags, len(flags), BASE, D, p, s, prior, limit,
                          counts, hits, len(hits))
            if status:
                raise ArithmeticError(f"Prime Grid scan failed at stage {status}")
            prior = limit
            total = sum(np.count_nonzero(flags[i:j]) for i, j in row_indices())
            matched = np.count_nonzero(flags[index])
            assert len(selected)-matched == counts[3]
            print("limit, total, matches, extra removals, CPU s",
                  limit, total, matched, int(counts[3]), round(cpu()-start, 3))
    assert int(counts[0]) + sum(1 for _ in small_primes(DEPTH)) == 28_191_098
    print("new primes, split primes, extra aligned, extra hits, alignment", counts.tolist())
    remaining = selected[flags[index] != 0]
    lost = selected[flags[index] == 0]
    records = hits[:int(counts[3])]
    assert np.array_equal(lost, np.sort(records[:, 0]))
    for label, factor in records:
        a, q = int(label), int(factor)
        assert DEPTH < q <= LAST and fmpz(q).is_prime()
        assert (a*a*residue(q)-1) % q == 0
    print("sample of new factors", records[:5].tolist())
    print("surviving runs", runs(remaining).tolist())
    print("SHA-256 of survivors", sha256(remaining).hexdigest())
    print("SHA-256 of new hit records", sha256(records).hexdigest())
    print("total CPU s", round(cpu()-start, 3))
    return remaining, records, total, counts


def horizon():
    ctx.threads = 1
    start = cpu()
    selected, flags = screen(pairs())
    remaining, records, total, counts = deeper(selected, flags, RECORD, S, coefficient, start)
    assert counts[2] == 1
    aligned = int(counts[4])
    assert fmpz(aligned).is_prime() and (D**2*coefficient(aligned)-1) % aligned == 0
    check_anchor(aligned)
    assert (total, len(remaining)) == (6_752_618, 312_990)
    assert all(shared_factor(int(a)) == 1 for a in remaining)
    assert sha256(remaining).hexdigest() == "c12989251f0b895856daaabb761cc9ef0121e1140eaf9ef54150b77686618a69"
    assert sha256(records).hexdigest() == "d558338f153e48b13c95e6ee036ce49d5291c359e1219a75b7125f23ac17fc06"
    return remaining, records


def shifted_horizon():
    from grid_record_neighbor import SHIFTED_P, SHIFTED_S, coefficient as shifted_c, viewer

    ctx.threads = 1
    ctx.prec = 180
    start = cpu()
    selected, flags = viewer()
    remaining, records, total, counts = deeper(selected, flags, SHIFTED_P, SHIFTED_S, shifted_c, start)
    assert counts[2] == 0 and (total, len(remaining)) == (6_755_802, 327_646)
    assert remaining[0] == 8_212_239
    assert sha256(remaining).hexdigest() == "07f6bb3f983e0349af8fe4f13979bbe64603122dd9366dcb39ec410ce68d00b5"
    assert sha256(records).hexdigest() == "3175de290455a30a8beb12bb5806e0b1fa5922f1dd652de47168c214ce53fc4d"
    return remaining, records


def export(labels, shifted=False):
    """Write prime endpoints and zero-based coordinates on the lower half."""
    filename = "grid_record_neighbor.csv.gz" if shifted else "grid_record_midpoints.csv.gz"
    target = Path(__file__).with_name(filename)
    with GzipFile(filename=str(target), mode="wb", compresslevel=4, mtime=0) as stream:
        stream.write(b"prime_A,midpoint,prime_B,x_A,y_A,x_B,y_B\n")
        for label in labels:
            a = int(label)
            row_a, col_a = divmod(LAST-a+D, WIDTH)
            row_b, col_b = divmod(LAST-a-D, WIDTH)
            x_a, y_a = WIDTH-1-col_a, WIDTH-1-row_a
            x_b, y_b = WIDTH-1-col_b, WIDTH-1-row_b
            assert (x_b-x_a, y_b-y_a) == (8076, 500)
            stream.write(f"{a-D},{a},{a+D},{x_a},{y_a},{x_b},{y_b}\n".encode())
    print(target, target.stat().st_size)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the replay")
    shifted = "--shifted" in argv
    survivors, _ = shifted_horizon() if shifted else horizon()
    if "--export" in argv:
        export(survivors, shifted)
