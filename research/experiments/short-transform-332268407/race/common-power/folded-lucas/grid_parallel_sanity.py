"""Cross-check prize-grid masks and compare screening with the original timing model."""
import json
from hashlib import sha256
from math import ceil, exp, expm1, log, log1p, prod
from pathlib import Path
from subprocess import check_output, run
from tempfile import TemporaryDirectory

import numpy as np

from grid_strip_holdout import small_primes

SIZE = 1024**2
LIMIT = 2_000_000
PRIMES = tuple(small_primes(LIMIT))
# A common upper-end size for the heuristic, matching the product-grid estimate.
LOG_N = (332_192_810+42)*log(2)
YEAR = 365*86400


def build(work, name):
    binary = work/name
    run(["rtk", "proxy", "clang++", "-O3", "-std=c++17", "-Wall", "-Wextra",
         name+".cpp", "-o", binary], check=True)
    return ["rtk", "proxy", binary]


def check_shape(work):
    baseline = work/"baseline"
    norm_file = work/"norm"
    run([*build(work, "grid_parallel_sanity"), baseline, norm_file], check=True)
    norm = np.fromfile(norm_file, dtype=np.uint8)
    assert len(norm) == SIZE and norm.max() == 1
    survivors = np.flatnonzero(norm).astype("<u4")
    digest = sha256(survivors.tobytes()).hexdigest()
    print("Squared-residue collision survivors", len(survivors), digest)
    report = check_output(build(work, "grid_parallel_shape"), text=True)
    assert len(survivors) == 116708 and f"survivors={len(survivors)} sha256={digest}" in report
    print(report, end="")
    # Independent Python affine screen, solving the linear congruence directly.
    affine = bytearray([1])*SIZE
    for p in PRIMES[2:]:
        step = pow(2, 332_192_812, p)
        start = -(1 + step*(1+6*SIZE))*pow(6*step, -1, p) % p
        if start < SIZE:
            affine[start::p] = bytes(1+(SIZE-1-start)//p)
    assert affine == baseline.read_bytes()
    print("Consecutive survivors", sum(affine))
    return len(survivors), sum(affine)


def check_product(work):
    raw = check_output([*build(work, "grid_parallel_trace_control"), "--ids"])
    ids = np.frombuffer(raw, dtype="<u4")
    assert len(ids) == 134739 and np.all(ids[:-1] < ids[1:])
    saved = Path("grid_parallel_traces.bits").read_bytes()
    actual = np.unpackbits(np.frombuffer(saved, dtype=np.uint8), bitorder="little")
    mask = np.zeros(SIZE, dtype=np.uint8)
    mask[ids] = 1
    witnesses = {351920: 7167757, 471157: 18354073, 485630: 3058399,
                 558132: 279666823, 890164: 2153089, 918526: 4307761}
    assert np.flatnonzero(actual != mask).tolist() == sorted(witnesses)
    for idx, divisor in witnesses.items():
        x, y = divmod(idx, 1024)
        k = (1+6*x)*(402653185+6*y)
        assert mask[idx] and not actual[idx]
        assert (1+pow(2, 332_192_810, divisor)*k) % divisor == 0
    print("Product survivors", int(actual.sum()), sha256(saved).hexdigest())
    return int(actual.sum())


def median_tests(probability):
    return ceil(log(.5)/log1p(-probability))


def benchmark():
    folder = Path("../../broad-screen")
    data = json.loads((folder/"cuda/summary.json").read_text())
    lead = json.loads((folder/"ranking.json").read_text())["leaders"][0]
    best = min(sum(row["seconds"]) for row in data["trials"] if row["exponent"] == lead["p"])
    full = best*lead["p"]/4096
    probability = 1/lead["odds_denominator"]
    tests = median_tests(probability)
    assert tests == data["equal_odds_tests_for_half"]
    assert abs(tests*full/YEAR-data["one_year_multiplier"]) < 1e-7
    annual = int(YEAR/full)
    print("T4 measured s, projected days, tests, device years", best, full/86400, tests, tests*full/YEAR)
    print("Annual tests, chance", annual, -expm1(annual*log1p(-probability)))
    return full, tests, annual, probability


def compare(product_count, norm_count, consecutive_count):
    full, mersenne_tests, annual, reference = benchmark()
    conditional = []
    for bound in (16411, LIMIT):
        p = prod(q/(q-1) for q in PRIMES if q <= bound)/LOG_N
        conditional.append(median_tests(p))
        print("Bound, reciprocal probability, trials", bound, 1/p, median_tests(p))
    past, present = conditional
    print("Within-product trial ratio, ratio to Mersenne", past/present, present/mersenne_tests)
    print("Break-even T4 days, one-year s/test", full*mersenne_tests/present/86400, YEAR/present)
    for name, count in [("Product", product_count), ("Norm", norm_count), ("Consecutive", consecutive_count)]:
        print(name, "rough modeled chance, grids for half at this yield",
              -expm1(count*log1p(-p)), ceil(present/count))
    # Extend the conventional rough-number heuristic using Mertens' product.
    for target in (reference, -expm1(log(.5)/annual), -expm1(log(.5)/14)):
        print("Target p, heuristic log2 cutoff", target, target*LOG_N/exp(0.5772156649015329)/log(2))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for replay")
    assert len(PRIMES) == 148933 and PRIMES[-1] == 1999993
    with TemporaryDirectory() as tmp:
        norm_count, consecutive_count = check_shape(Path(tmp))
        product_count = check_product(Path(tmp))
    compare(product_count, norm_count, consecutive_count)
