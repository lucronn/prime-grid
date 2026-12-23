"""Count signed prime-times-square hits by all five surviving residues of the grid."""
from ctypes import CDLL, c_int
from hashlib import sha256
from itertools import product
from math import isqrt
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time

from flint import ctx, fmpz
import numpy as np

from grid_record_level7 import DEGREE, reader
from grid_record_level7_order import levels, lower_bound
from grid_record_normscan import E, R, remaining_labels
from grid_run_theta import odd_pairs
from grid_seven_rotation import points, rotation
from grid_sphere_tree import tree

COLORS = [(x, y, z) for x, y, z in product(range(7), repeat=3)
          if (4*x*x + 3*y*y + z*z) % 7 == 1]
ROWS = [0, 2, 5, 3, 4]
DEPTH = (E-3)//2


def build(folder):
    path = Path(folder)/"level7.dylib"
    run(["rtk", "proxy", "clang++", "-std=c++17", "-O3", "-Wall", "-Wextra",
         "-dynamiclib", str(Path(__file__).with_suffix(".cpp")), "-o", str(path)], check=True)
    lib = CDLL(str(path))
    indices = np.ctypeslib.ndpointer(dtype=np.int32, flags="C_CONTIGUOUS")
    words = np.ctypeslib.ndpointer(dtype=np.uint64, flags="C_CONTIGUOUS")
    lib.evolve.argtypes = [c_int]*3 + [indices]*4 + [words]*2
    lib.evolve.restype = c_int
    return lib


def transitions(width, logs):
    modulus = 4*width
    roots = {b*b % (2*modulus): b for b in logs}
    assert len(roots) == len(logs) == width
    edges = np.empty((width//2, 2, 2), np.int32)
    output = np.empty(width//2, np.int32)
    for i in range(width//2):
        a = 1 + 4*i
        b = roots[(-3-4*a*a) % (2*modulus)]
        output[i] = logs[b]
        for side, sign in enumerate((-1, 1)):
            d = (2*sign*a-1) % modulus
            dest = b*pow(d, -1, 2*width) % (2*width)
            assert dest % 4 == 1
            edges[i, side] = (dest//4, logs[d])
    half = width//4
    assert np.array_equal(output[:half], output[half:])
    left, right = edges[:half], edges[half:]
    assert np.array_equal(left[:, :, 0], right[:, :, 0])
    assert np.all((left[:, :, 1] ^ right[:, :, 1]) == width//2)
    assert sorted(left[:, :, 0].flat) == list(range(width//2))
    return left, output[:half]


def tables(lib, width):
    """Return all seven normalized rows, with columns indexed by z = 1 + 4i."""
    assert 128 <= width <= 1024 and width & (width-1) == 0
    h = width.bit_length()+1
    modulus = 4*width
    logs = {pow(5, i, modulus): i for i in range(width)}
    edges, shifts = transitions(width, logs)
    assert len(COLORS) == 56
    perms = np.empty((2, 56), np.int32)
    for side, sign in enumerate((-1, 1)):
        for i, (x, y, z) in enumerate(COLORS):
            dest = (4*z % 7, (sign*x-4*y) % 7, (sign*x+12*y) % 7)
            perms[side, i] = COLORS.index(dest)
        assert sorted(perms[side]) == list(range(56))
    color_z = np.array([z for _, _, z in COLORS], np.int32)
    first = (h-1)//2
    assert 2*first+3 >= h+1
    seed = np.zeros((width//2, 56, width//64), np.uint64)
    for u, y, z in tree(first):
        slope = u*pow(y, -1, 2*width) % (2*width)
        color = tuple(value*pow(4, first, 7) % 7 for value in (u, y, z))
        j = logs[y % modulus]
        seed[slope//4, COLORS.index(color), j//64] ^= 1 << (j % 64)
    checkpoint = 2*width+h
    packed = np.zeros((checkpoint+width, 7, width//64), np.uint64)
    cycle = lib.evolve(width, first, checkpoint, edges, perms, color_z, shifts, seed, packed)
    assert cycle == 1, "The complete state must repeat before reducing large depths"
    order = np.array([logs[t] for t in range(1, modulus, 4)])
    unpacked = np.unpackbits(packed.astype("<u8", copy=False).view(np.uint8),
                             axis=2, bitorder="little")

    def read(depth):
        if depth < first:
            answer = np.zeros((7, width), np.uint8)
            for _, _, z in tree(depth):
                answer[z*pow(4, depth, 7) % 7, z//4 % width] ^= 1
            return answer
        if depth >= checkpoint:
            depth = checkpoint + (depth-checkpoint) % width
        return unpacked[depth][:, order]
    return read


def fold(table, width):
    return np.bitwise_xor.reduce(table.reshape(len(table), -1, width), axis=1)


def trace_power(z, degree, k, modulus):
    """V_k(z, 2^degree), retaining the determinant when low degrees matter."""
    q = pow(2, degree, modulus)
    if q == 0:
        return pow(z, k, modulus)
    left, right, norm = 2, z, 1
    for bit in bin(k)[2:]:
        middle = (left*right-z*norm) % modulus
        if bit == "0":
            left, right = (left*left-2*norm) % modulus, middle
            norm = norm*norm % modulus
        else:
            left, right = middle, (right*right-2*q*norm) % modulus
            norm = norm*norm*q % modulus
    return left


def exact(read, degree):
    width = read(0).shape[1]
    answer = np.zeros((7, width), np.uint8)
    for lower, k in levels(degree):
        source = read(lower//2)
        cols = [trace_power(t, lower, k, 4*width)//4 for t in range(1, 4*width, 4)]
        assert sorted(cols) == list(range(width))
        rows = []
        for c in ROWS:
            start = c*pow(2, lower//2, 7) % 7
            end = trace_power(start, lower, k, 7)*pow(4, degree//2, 7) % 7
            rows.append(end)
            answer[end, cols] ^= source[c]
        assert sorted(rows) == sorted(ROWS)
    return answer


def direct(read, degree):
    """Independently identify hits and lower-order primes using factorizations."""
    width = read(0).shape[1]
    ordinary = np.zeros((7, width), np.uint8)
    full = ordinary.copy()
    lower_primes = set()
    checked = 0
    for d in range(1, degree+1, 2):
        if degree % d:
            continue
        scale = 1 << (d+2)
        for t in range(1, isqrt(scale)+1, 2):
            if not t % 3:
                continue
            z = t if t % 4 == 1 else -t
            row = z*pow(4, d//2, 7) % 7
            pos = (row, z//4 % width)
            n = scale-z*z
            if d < degree:
                odd = [int(p) for p, e in fmpz(n).factor() if e % 2]
                if len(odd) == 1:
                    lower_primes.add(odd[0])
                continue
            checked += 1
            if not odd_pairs(n):
                continue
            ordinary[pos] ^= 1
            if row in ROWS:
                p, = [int(p) for p, e in fmpz(n).factor() if e % 2]
                if p not in lower_primes:
                    full[pos] ^= 1
    assert np.array_equal(read(degree//2), ordinary)
    assert np.array_equal(exact(read, degree), full)
    return checked


def second_tree(read):
    width = read(0).shape[1]
    for m in range(1, 17):
        _, y, _ = points(m)
        t = -y[y % 3 != 0]
        assert np.all(t % 4 == 1)
        actual = np.zeros((7, width), np.uint8)
        np.bitwise_xor.at(actual, (t*pow(4, m, 7) % 7, t//4 % width), 1)
        assert np.array_equal(actual[ROWS[:3]], read(m)[ROWS[:3]])


def check_rotations(read):
    checked = 0
    width = read(0).shape[1]
    for h in range(2, width.bit_length()):
        p = 1 << h
        _, gamma = rotation(p)
        mapping = (np.arange(1, 4*p, 4)*pow(gamma, 4, 4*p) % (4*p))//4
        for m in range(p-1, 2*p+8):
            earlier = fold(read(m)[:6], p)
            later = fold(read(m+4)[:6], p)
            delta = earlier ^ later[:, mapping]
            assert np.all(delta[0] == (m == p-1))
            if m >= p:
                assert np.all(delta[[2, 5]] == (m == p))
            checked += p if m == p-1 else 3*p
    return checked


def report(read):
    matrix = reader()
    bound = lower_bound()
    expected = {
        E-2: "5c4eb33acf27e3b27b001d29db51dc309d1017c85e2f1084a9fa0c3c0c38f370",
        DEGREE: "420d3f8ec1e10f593a98a95830b4ce95ef942a62953f4702969ec934c697ac5d",
    }
    for degree in (E-2, DEGREE):
        for lower, _ in levels(degree):
            assert np.array_equal(fold(read(lower//2)[[3, 4]], 8), matrix(lower))
        assert degree > bound
        raw = read(degree//2)[ROWS]
        full = exact(read, degree)[ROWS]
        assert sha256(full).hexdigest() == expected[degree]
        print("Degree", degree, "actual residues", [c*pow(2, degree//2, 7) % 7 for c in ROWS])
        print("Ordinary", raw.sum(axis=1).tolist(), "exact", full.sum(axis=1).tolist(),
              "total", int(full.sum()), "SHA-256", sha256(full).hexdigest())
        for h in range(5, full.shape[1].bit_length()+2):
            print("Mod", 1 << h, "column 1", fold(full, 1 << (h-2))[:, 0].tolist())
    bins = np.zeros(7, np.int64)
    for _, labels in remaining_labels():
        bins += np.bincount((1+pow(2, R, 7)*labels)*pow(4, DEPTH, 7) % 7, minlength=7)
    assert bins[1] == bins[6] == 0
    assert bins[ROWS].tolist() == [2615244, 2615503, 2614387, 2615305, 2615348]
    print("Survivors", bins[ROWS].tolist(), int(sum(bins[ROWS[:3]])), int(sum(bins)))


def main():
    ctx.threads = 1
    with TemporaryDirectory() as folder:
        lib = build(folder)
        start = process_time()
        small = tables(lib, 128)
        read = tables(lib, 1024)
        print("Transfers CPU seconds", round(process_time()-start, 3))
        for m in [*range(420), DEPTH, DEGREE//2]:
            assert np.array_equal(small(m), fold(read(m), 128))
        second_tree(read)
        traces = sum(direct(read, d) for d in (5, 7, 11, 13, 17, 19, 23, 25, 35))
        rotations = check_rotations(read)
        assert (traces, rotations) == (130195, 4245388)
        print("Direct traces", traces, "rotation cells", rotations)
        report(read)
        print("Total CPU seconds excluding compiler", round(process_time()-start, 3))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    main()
