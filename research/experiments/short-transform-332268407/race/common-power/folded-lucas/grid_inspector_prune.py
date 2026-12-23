"""Bounded replay of the 27-bit address screen at a deeper trial limit."""

import resource
from hashlib import sha256
from itertools import pairwise
from math import isqrt, prod
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np
from flint import arb, ctx

from grid_inspector_union import ARCHIVE, COUNT, VARIABLE, fixed
from grid_inspector_union_audit import auxiliary

CUTS = (2**12, 2**20, 2**21, 2_277_377)
SIZE = COUNT // 8
EXPECTED = (
    (
        62_708_625,
        "bff19146e9d4ab1bbb28a48d38737fc4256eee36d11815d06e09969b62b2ab36",
        10_758_239,
    ),
    (
        37_857_177,
        "b19ca4175e94ec5b595702ed9585127d8ce8da403a573b82a830c3249894b68e",
        6_468_427,
    ),
    (
        36_059_424,
        "d4402879d4a46aac27cecd04eaaaed6d9b7bf72e5df2fd55bd81490a8b649d26",
        6_160_467,
    ),
    (
        35_854_098,
        "98136eedea965af8c1f1ff1d311448611bcdb723685ab1b7c8192ca2fa07b45a",
        6_125_688,
    ),
)


def prime_list(limit):
    keep = np.ones(limit + 1, dtype=np.bool_)
    keep[:2] = False
    for p in range(2, isqrt(limit) + 1):
        if keep[p]:
            keep[p * p :: p] = False
    return np.flatnonzero(keep).tolist()


def records(primes):
    capacity = sum(p % 8 == 1 for p in primes) + len(CUTS)
    out = np.zeros((capacity, 29), dtype=np.uint32)
    extra = []
    k = 0
    for lo, hi in zip((0, *CUTS), CUTS):
        free = []
        for p in primes:
            if lo < p <= hi and p % 8 == 1:
                low = [pow(x, 4, p) for x in VARIABLE[:13]]
                high = [pow(x, -4, p) for x in VARIABLE[13:]]
                out[k] = (p, -pow(8 * fixed(p), 4, p) % p, *low, *high)
                k += 1
                dim = low.count(1) + high.count(1)
                if dim:
                    free.append((p, dim))
        if lo >= 4096:
            extra.extend(free)
        k += 1
    assert k == capacity and len(extra) == 14 and all(d == 1 for p, d in extra)
    assert extra[-1] == (2_105_881, 1)
    print("Primes with free coordinates above 4096", extra)
    return out


def generate(primes):
    source = Path(__file__).with_suffix(".cpp")
    with TemporaryDirectory() as name:
        binary = Path(name) / "prune"
        run(["c++", "-O3", "-std=c++17", str(source), "-o", str(binary)], check=True)
        stream = records(primes).tobytes()
        raw = run([str(binary)], input=stream, capture_output=True, check=True)
        print(raw.stderr.decode().strip())
    assert len(raw.stdout) == SIZE * len(CUTS)
    return np.frombuffer(raw.stdout, dtype=np.uint8).reshape(len(CUTS), SIZE)


def audit(primes, cut, mask):
    # Direct modular products and fourth powers at a spread of positions.
    samples = [0, COUNT - 1] + [1 << j for j in range(27)]
    samples += [((j + 1) * 35218621) % COUNT for j in range(96)]
    q = [p for p in primes if p <= cut and p % 8 == 1]
    mod = np.array(q, dtype=np.int64)
    base = np.full(len(q), 8, dtype=np.int64)
    for k in ARCHIVE:
        base = base * np.array([pow(2, k, p) - 1 for p in q]) % mod
    units = [np.array([v % p for p in q]) for v in VARIABLE]
    for s in samples:
        row = base
        for i, u in enumerate(units):
            if s >> i & 1:
                row = row * u % mod
        y = row * row % mod
        direct = np.all((1 + y * y) % mod)
        assert direct == (int(mask[s >> 3]) >> (s & 7) & 1)


def report(primes, cut, mask):
    count = int(np.bitwise_count(mask).sum())
    digest = sha256(mask).hexdigest()
    print(cut, count, digest)
    eligible = [p for p in primes if 17 < p <= cut and p % 8 == 1]
    print(
        "Eligible above 17",
        len(eligible),
        "predicted",
        COUNT * prod(1 - 4 / (p - 1) for p in eligible),
    )
    density = arb(1)
    for p in primes:
        if p > cut:
            break
        density *= arb(p) / (p - 1)
    r = density / (332436920 * arb(2).log())
    n = -arb(2).log() / (1 - r).log()
    print("50% crossing", n.str(14))
    matches, reference, median = EXPECTED[CUTS.index(cut)]
    assert (count, digest) == (matches, reference) and median - 1 < n < median


def free_coordinate_budget():
    odd = 1
    for v in VARIABLE:
        h = v**4 - 1
        odd *= h // ((h & -h) * 17)
    bits = odd.bit_length()
    remaining = bits // 21
    gain = (arb(4) * remaining / (CUTS[-1] - 5)).exp()
    assert gain < arb("1.017")
    print("Budget bits, remaining primes, multiplier", bits, remaining, gain.str(12))


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (7, 8))
    ctx.prec = 128
    start = process_time()
    assert tuple(auxiliary()) == VARIABLE
    free_coordinate_budget()
    primes = prime_list(CUTS[-1])
    masks = generate(primes)
    for cut, mask in zip(CUTS, masks):
        report(primes, cut, mask)
    for earlier, current in pairwise(masks):
        assert np.all((current & earlier) == current)
    audit(primes, CUTS[-1], masks[-1])
    print("Python CPU seconds", process_time() - start)
