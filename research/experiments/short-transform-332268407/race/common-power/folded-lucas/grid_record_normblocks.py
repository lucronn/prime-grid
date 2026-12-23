"""Check sparse primitive points in the Prime Grid and in the full divisor file."""
from collections import Counter
from ctypes import CDLL, c_int
from hashlib import sha256
from math import comb, gcd, isqrt
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time

from flint import ctx, fmpz
import numpy as np

from grid_record_normscan import LAST, RECORDS, RECORD_SHA, remaining_labels
from grid_record_pellstrip import mul
from grid_record_phasepair import direct, primitive_points
from grid_sphere_tree import viewer
from grid_translate_family import B, J, R

C = 1 << B
WORD = (1 << 64)-1


def gap(size):
    return (3*(size*WORD)**2 + LAST**2*(1+2*J+2*C*C)).bit_length()


def cramer(dim, span):
    size = comb(dim+span, dim)
    return (dim+1)*(2*span)**dim*gap(size)


def bounds():
    assert (C, J, R, LAST) == (134217728, 189812531, 166096393, 536838145)
    assert gap(17) == 138
    assert cramer(16, 1) == 153747456 < R <= cramer(17, 1)
    limits = [(1, 250145), (2, 293), (3, 32), (4, 10), (5, 5), (6, 3), (8, 2)]
    for dim, span in limits:
        assert cramer(dim, span) < R <= cramer(dim, span+1)
    print("Arbitrary slots, gap, Cramer bound", 17, gap(17), cramer(16, 1))
    print("Dimensions and maximum total degrees", limits)
    assert 2*C*C-J*J == 94338007
    # Bound (sqrt(2)*C+J+1)/sqrt(2*C*C-J*J-1) by (1+sqrt(2))^12.
    a, b = 1, 0
    for _ in range(12):
        a, b = mul((a, b), (1, 1))
    assert (J+isqrt(2*C*C)+2)**2 < (a+b*1414//1000)**2*(2*C*C-J*J-1)
    assert LAST*242**13 < (1 << 48)*100**13
    assert LAST*isqrt(2*C*C)+LAST+1 < 1 << 58


def grid():
    """Map every primitive representation to its two complementary denominators."""
    y0 = 1 << 14
    labels = [z for z in range(1, isqrt(2*y0*y0)+1, 2)
              if z % 3 and 2*y0*y0-z*z <= LAST]
    flags = viewer(29, labels)
    stats = Counter()
    for index, (z, flag) in enumerate(zip(labels, flags, strict=True)):
        n = 2*y0*y0 - z*z
        factors = [(int(q), int(k)) for q, k in fmpz(n).factor()]
        assert bool(flag) == bool(fmpz(n).is_prime())
        points = primitive_points(n, factors)
        if not index % 53:
            assert {(abs(x), y) for x, y in points} == set(direct(n))
            stats["direct"] += 1
        divisors = {1}
        for p, exponent in factors:
            divisors |= {v*p**exponent for v in divisors}
        found = set()
        for x, y in points:
            d = n//gcd(n, *mul((x, y), (z, -y0)))
            e = n//gcd(n, *mul((x, y), (z, y0)))
            assert d*e == n and gcd(d, e) == 1
            found.update((d, e))
        assert found == divisors and len(found) == 2*len(points)
        stats["primes"] += int(flag)
        stats["proper powers"] += int(len(points) == 1 and not flag)
        stats["second points"] += len(points)-1
    print("Grid labels", len(labels), dict(stats))
    assert (len(labels), stats["primes"], stats["second points"]) == (7662, 1447, 15135)
    assert stats["proper powers"] == 0


def compare_example(j, p, row):
    """Independently verify the three norm coefficients and both divisions."""
    x, y, s, t = map(int, row)
    assert 0 < s < t
    assert x*x-2*y*y == p*p
    assert x*s-2*y*t == p*p*j
    assert s*s-2*t*t == p*p*(j*j-2*C*C)
    assert (x+s*pow(2, R, p)) % p == (y+t*pow(2, R, p)) % p == 0
    assert gcd(x, y, p) == 1
    print("j, p, x0, y0, x1, y1", j, p, x, y, s, t)


def full():
    hits = np.fromfile(RECORDS, "<i4").reshape(-1, 2)
    assert sha256(hits).hexdigest() == RECORD_SHA and len(hits) == 2912127
    assert sum(len(row) for _, row in remaining_labels()) == 13075787
    with TemporaryDirectory() as folder:
        lib = Path(folder)/"blocks.so"
        run(["c++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-shared", "-fPIC",
             Path(__file__).with_suffix(".cpp"), "-o", lib], check=True)
        verify = CDLL(str(lib)).check_blocks
        verify.argtypes = [np.ctypeslib.ndpointer(np.int32, flags="C_CONTIGUOUS"), c_int,
                           np.ctypeslib.ndpointer(np.int64, flags="C_CONTIGUOUS")]
        verify.restype = None
        rows = np.empty((8, 4), np.int64)
        start = process_time()
        verify(hits, len(hits), rows)
        print("CPU seconds for full list", round(process_time()-start, 3))
        small = hits[np.isin(hits[:, 1], [522987967, 522463679], kind="sort")]
        assert small.tolist() == [[6226743, 522987967], [-99300415, 522463679]]
        verify(small, len(small), rows)
        for (j, p), row in zip(small.tolist(), rows[:2], strict=True):
            compare_example(j, p, row)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use assertions for the replay")
    ctx.threads = 1
    bounds()
    grid()
    full()
