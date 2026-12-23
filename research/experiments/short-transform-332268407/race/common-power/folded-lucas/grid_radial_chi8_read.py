"""Check a single positive theta series and evaluate sparse groups at small scale."""
from collections import Counter, defaultdict
from ctypes import CDLL, c_bool, c_uint32, c_uint64
from math import gcd, isqrt, prod
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np
from flint import ctx, fmpz, fmpz_poly

from grid_circle_certified import verify
from grid_radial_chi8 import assignment, multiplier
from grid_radial_chi8_bound import chi
from grid_radial_eisenstein import read
from grid_radial_theta_batch import timed

R = 47
FACTORS = (R, 1009)
Q = prod(FACTORS)
P = 3*5*7*11
B = 27*25*49*11


def theta_check():
    """Integer polynomial product vs two independently generated Lambert series."""
    limit = 65_536
    theta = [0]*(limit+1)
    scaled = [0]*(limit+1)
    theta[0] = scaled[0] = 1
    for x in range(1, isqrt(limit)+1):
        theta[x*x] = 2
        if 2*x*x <= limit:
            scaled[2*x*x] = 2
    series = (fmpz_poly(theta)**3*fmpz_poly(scaled)).truncate(limit+1)
    first = [0]*(limit+1)
    second = [0]*(limit+1)
    for d in range(1, limit+1, 2):
        sign = chi(d)
        for k in range(1, limit//d+1):
            first[k*d] += sign*d
            second[k*d] += sign*k
    assert series[0] == 1
    assert all(series[m] == -2*first[m]+8*second[m] for m in range(1, limit+1))
    pairs = 0
    for b in range(1, 1025, 2):
        if B % b:
            continue
        scale = -2*(1+4*chi(b))*first[b]
        assert scale % R
        for n in range(5, limit//b+1, 8):
            if gcd(n, b) == 1:
                assert series[b*n] == scale*first[n]
                pairs += 1
    print("Integer theta coefficients, scaled identities", limit, pairs)


def local(n):
    result = 1
    for p, e in fmpz(n).factor():
        w = chi(int(p))*int(p)
        result = result*sum(w**k for k in range(e+1)) % R
    return result


def samples():
    rows = []
    counts = Counter()
    for k, z in ((53, 0), (125, 0), (217, 0), (309, 0), (417, 0), (511, 1)):
        u = next(u for u in range(2+k//4*4, 4*P, 4) if gcd(1+2*Q*u, P) == 1)
        groups = defaultdict(list)
        for a in range(1, 4097):
            if 2*B % a:
                continue
            power, g, h = assignment(a, Q, u)
            f = multiplier(power, g, k, Q, u, z, P)
            n = 1+2*Q*h*f
            assert n % 8 == 5 and n % Q == 1 and B % (g*h) == 0
            assert gcd(n, P) == gcd(1+2*Q*a*k, P)
            if gcd(n, P) != 1 or n >= Q**3 or n >= 10**13:
                continue
            center, b = 2*Q*(B//g)*f, B//(g*h)
            assert 0 < center < 2**64 and b*n == center+b
            counts["shifted" if z else "unshifted"] += 1
            counts["reassigned"] += a % 11 == 0 and g == 1
            groups[center].append(b)
        rows.extend((center, np.array(offsets, dtype="<u4")) for center, offsets in groups.items())
    assert counts["shifted"] and counts["reassigned"]
    print("Small group counts", len(rows), dict(counts))
    return rows


def prepare(limit):
    """Screen once and drop all zero pair weights, including multiples of r."""
    flags = np.ones(limit+1, dtype=bool)
    flags[:2] = False
    for p in (2, 3, 5, 7, 11, *FACTORS):
        flags[::p] = False
    d = np.flatnonzero(flags).astype("<u4")
    inverse = np.array([0]+[pow(i, -1, R) for i in range(1, R)], dtype=np.int32)
    sign = np.array([0, 1, 0, -1, 0, -1, 0, 1], dtype=np.int32)
    residues = (d % R).astype(np.int32)
    weight = (sign[d % 8]*(residues-inverse[residues])) % R
    useful = weight != 0
    return np.column_stack((d[useful], weight[useful])).astype("<u4")


def benchmark(extract):
    rows = samples()
    labels = [center//int(b)+1 for center, offsets in rows for b in offsets]
    assert len(labels) == len(set(labels)) == 420
    assert len(rows) == len({center for center, _ in rows}) == 24
    for b in {int(b) for _, offsets in rows for b in offsets}:
        assert -2*(1+4*chi(b))*local(b) % R
    limit = isqrt(max(labels))
    assert limit < 2**32
    start = process_time()
    terms = prepare(limit)
    print("Largest label, trial limit, retained d, preparation ms", max(labels),
          limit, len(terms), 1000*(process_time()-start))
    inputs = []
    for center, offsets in rows:
        assert len(set(offsets)) == len(offsets)
        top = isqrt(center//int(offsets.min())+1)
        inputs.append((center, offsets, int(terms[:, 0].searchsorted(top, side="right"))))
    separate_count = sum(int(terms[:, 0].searchsorted(isqrt(n), side="right")) for n in labels)
    grouped_count = sum(count for _, _, count in inputs)
    print("Primary remainders, separate and grouped", separate_count, grouped_count)

    def evaluate(grouped):
        output = []
        for center, offsets, count in inputs:
            scores = np.zeros(len(offsets), dtype="<u4")
            extract(terms, count, center, int(offsets.max()), offsets, len(offsets), R, grouped, scores)
            output.extend(scores.tolist())
        return output

    separate, ms1 = timed(lambda: evaluate(False))
    shared, ms2 = timed(lambda: evaluate(True))
    primes, ms3 = timed(lambda: [bool(fmpz(n).is_prime()) for n in labels])
    assert shared == separate == [local(n) for n in labels]
    assert all(not flag or score == 0 for flag, score in zip(primes, shared, strict=True))
    witnesses = [any(verify(n, FACTORS, base) for base in range(2, 10)) if value == 0 else False
                 for n, value in zip(labels, shared, strict=True)]
    assert witnesses == primes
    assert sum(primes) == 77 and shared.count(0) == 89
    # R is small. Use blocks with fewer than R distinct ranks for the locator.
    kinds = Counter()
    for start in range(0, len(labels), 19):
        values = shared[start:start+19]
        hits = [i for i, x in enumerate(values) if x == 0]
        kind, index = read(enumerate(values), R)
        assert kind == ("empty" if not hits else "single" if len(hits) == 1 else "multiple")
        if kind == "single":
            assert hits == [index]
        kinds[kind] += 1
    print("Labels, distinct, primes, composite zeros, locator", len(labels), len(set(labels)),
          sum(primes), shared.count(0)-sum(primes), dict(kinds))
    print("Separate coefficient, grouped coefficient and FLINT ms", ms1, ms2, ms3)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    ctx.threads = 1
    theta_check()
    with TemporaryDirectory() as directory:
        library = Path(directory)/"read.dylib"
        run(["c++", "-O3", "-std=c++17", "-shared", "-fPIC",
             str(Path(__file__).with_suffix(".cpp")), "-o", str(library)], check=True)
        lib = CDLL(str(library))
        vector = np.ctypeslib.ndpointer(dtype=np.uint32, ndim=1, flags="C_CONTIGUOUS")
        matrix = np.ctypeslib.ndpointer(dtype=np.uint32, ndim=2, flags="C_CONTIGUOUS")
        lib.extract.argtypes = [matrix, c_uint32, c_uint64, c_uint32, vector,
                                c_uint32, c_uint32, c_bool, vector]
        lib.extract.restype = None
        benchmark(lib.extract)
