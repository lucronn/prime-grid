"""Local sieve and out-of-sample density checks on the split −7 norm grid."""
import json
from collections import Counter
from hashlib import sha256
from math import ceil, exp, expm1, gcd, log, log1p, pi, prod, sqrt
from pathlib import Path
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_sphere_autoec import LEVEL, candidate, label_mod, test_label
from grid_strip_holdout import small_primes

STOPS = (11, 23, 47, 101, 401, 1021, 4093, 16381)
PRIMES = list(small_primes(STOPS[-1]))
EXPECTED = 22_526_459
DIGEST = "838f5c5f71b00a5c76a1291f42e11831be64eb8b771fa0c48f1b5147581cafb5"


def norm_multiplier(limit):
    """Heuristic prime intensity after a screen of random −7 norms."""
    def chi(p):
        if p == 7:
            return 0
        return 1 if p % 7 in (1, 2, 4) else -1

    survival = prod((1-1/p)*(1-chi(p)/p) for p in PRIMES if p <= limit)
    return sqrt(7)/(pi*survival)


def target():
    rate = norm_multiplier(STOPS[-1])/(LEVEL*log(2))
    return rate, ceil(log(0.5)/log1p(-rate))


def period(p):
    """Find the two classes at level one, then scale them by the level."""
    u = (1+int(fmpz(-7).sqrtmod(p)))*pow(2, -1, p) % p
    v = (1-u) % p
    assert u*v % p == 2 and u != v
    ratio = v*pow(u, -1, p) % p
    x = u
    root = None
    for i in range(p-1):
        if x == p-1:
            root = i
        x = x*ratio % p
        if x == u:
            break
    length = i+1
    assert x == u and (p-1) % length == 0
    if root is None:
        return length, ()
    classes = (LEVEL*root % length, LEVEL*(1-root) % length)
    assert classes[0] != classes[1]
    assert all(label_mod(LEVEL, b, p) == 0 for b in classes)
    return length, classes


def production():
    assert fmpz(LEVEL).is_prime() and PRIMES[-1] < 2*LEVEL+1
    periods = {p: period(p) for p in PRIMES if p != 2 and p % 7 in (1, 2, 4)}
    stop = LEVEL//2+1
    middle = (LEVEL+3)//4
    counts = Counter()
    digest = sha256()
    block = 1 << 22
    _, half = target()
    skip = EXPECTED-half
    for start in range(0, stop, block):
        length = min(block, stop-start)
        assert length % 4 == 0
        mask = bytearray([1, 0, 0, 1])*(length//4)
        if not start:
            mask[0] = 0
        cut = max(0, min(middle-start, length))
        previous = 0
        for limit in STOPS:
            for p, (stride, classes) in periods.items():
                if previous < p <= limit:
                    for residue in classes:
                        offset = (residue-start) % stride
                        mask[offset::stride] = bytes(len(range(offset, length, stride)))
            counts[limit] += mask.count(1)
            counts[limit, "fast"] += mask.count(1, cut)
            counts[limit, "zero"] += mask[::4].count(1)
            previous = limit
        digest.update(mask)
        survivors = np.flatnonzero(np.frombuffer(mask, dtype=np.uint8))+start
        for bound in (65535, (1 << 20)-1):
            counts["short", bound] += int(np.count_nonzero(LEVEL-2*survivors <= bound))
        used = survivors[skip:]
        skip = max(0, skip-len(survivors))
        if len(used):
            if not counts["target_b"]:
                counts["target_b"] = int(used[0])
            counts["sum_b"] += int(used.sum())
            counts["tested"] += len(used)
    assert counts[STOPS[-1]] == EXPECTED and digest.hexdigest() == DIGEST
    assert counts["tested"] == half
    assert counts[401] == 33_677_010
    print("SHA-256 of one survivor byte per b", digest.hexdigest())
    unrestricted = sum(bool(v) for _, v in periods.values())
    eligible = sum(any((x-r) % gcd(d, 4) == 0 for x in classes for r in (0, 3))
                   for d, classes in periods.values())
    assert (len(periods), unrestricted, eligible) == (940, 537, 419)
    print("Split primes, unrestricted and eligible strikes", len(periods), unrestricted, eligible)
    initial = {r: len(range(4 if r == 0 else 3, stop, 4)) for r in (0, 3)}
    for limit in STOPS:
        marginals = dict(initial)
        for p, (stride, classes) in periods.items():
            if p <= limit:
                common = gcd(stride, 4)
                for r in marginals:
                    hits = sum((x-r) % common == 0 for x in classes)
                    marginals[r] *= 1-hits*common/stride
        rate = norm_multiplier(limit)/(LEVEL*log(2))
        mean = counts[limit]*rate
        print("Cutoff, independent, actual, b=0 mod 4, fast half, model mean and chance",
              limit, round(sum(marginals.values())), counts[limit], counts[limit, "zero"],
              counts[limit, "fast"], round(mean, 6), round(-expm1(-mean), 6))
    return counts


def holdout():
    """All eligible prime levels above the original 335-bit checks through 2255."""
    levels = [n for n in range(359, 2256, 24) if fmpz(n).is_prime()]
    assert len(levels) == 34
    low, high = 401, STOPS[-1]
    low_wheel = fmpz.primorial_ui(low)
    high_wheel = fmpz.primorial_ui(high)
    early, late = norm_multiplier(low), norm_multiplier(high)
    groups = ("all", "fast", "slow", "zero", "three")
    counts = {name: Counter() for name in groups}
    zero_levels = expected_empty = checked = direct = 0
    level_hits = Counter()
    clusters = []
    for level in levels:
        predicted = early/(level*log(2))
        refined = late/(level*log(2))
        survivors = hits = deep = 0
        for b in range(3, level//2+1):
            if b % 4 not in (0, 3):
                continue
            checked += 1
            n = fmpz(candidate(level, b)[0])
            names = ("all", "fast" if 4*b >= level else "slow",
                     "zero" if b % 4 == 0 else "three")
            if n.gcd(low_wheel) != 1:
                continue
            survivors += 1
            sifted = n.gcd(high_wheel) == 1
            deep += sifted
            positive = sifted and bool(n.is_probable_prime())
            if positive:
                assert test_label(level, b)
            if level <= 503:
                assert bool(n.is_prime()) == positive
                direct += 1
            hits += positive
            for name in names:
                row = counts[name]
                row["low"] += 1
                row["upper prediction"] += early/late
                row["upper"] += sifted
                row["prediction"] += predicted
                row["refined"] += refined*sifted
                row["variance"] += refined*(1-refined)*sifted
                row["hits"] += positive
        zero_levels += hits == 0
        expected_empty += (1-predicted)**survivors
        level_hits[hits] += 1
        clusters.append((hits, refined*deep))
    print("Held-out levels, labels, FLINT is_prime comparisons, empty expected/actual",
          len(levels), checked, direct, round(expected_empty, 4), zero_levels)
    print("Levels by prime count", sorted(level_hits.items()))
    for name, row in counts.items():
        print(name, {key: round(value, 4) for key, value in row.items()})
    ratio = counts["all"]["hits"]/counts["all"]["refined"]
    residual = sum((observed-ratio*expected)**2 for observed, expected in clusters)
    se = sqrt(residual*len(levels)/(len(levels)-1))/counts["all"]["refined"]
    print("Level-clustered calibration ratio and descriptive SE", ratio, se)


def costs(counts):
    timing = Path(__file__).resolve().parents[2]/"broad-screen/cuda/summary.json"
    seconds = json.loads(timing.read_text())["trials"][0]["checked_ms"]/1000
    rate, half = target()
    fastest = 3*LEVEL-LEVEL//2-7
    slowest = 3*LEVEL-3-7
    budget = 365*86400
    print("Per-survivor model rate and half-chance trials", rate, half)
    for name, products in (("low b", slowest), ("high b", fastest), ("Fermat", LEVEL)):
        trials = int(budget/(seconds*products))
        probability = -expm1(trials*log1p(-rate))
        print(name, "days, trials per year and probability percent",
              round(seconds*products/86400, 4), trials, 100*probability)
    assert half <= counts[STOPS[-1], "fast"]
    products = (3*LEVEL-7)*half-counts["sum_b"]
    print("Last b, largest m, 50% model years in decreasing b, target seconds per trial",
          counts["target_b"], LEVEL-2*counts["target_b"], products*seconds/budget, budget/half)
    for bound in (65535, (1 << 20)-1):
        subset = counts["short", bound]
        print("Short trace m upper bound, survivors, chance percent",
              bound, subset, -100*expm1(subset*log1p(-rate)))
    for bits in (64, 128):
        projected = exp(float(arb.const_euler()))*bits/LEVEL
        print("Free sieve bits, projected survivors and five-pick percent", bits,
              round(EXPECTED*rate/projected), -100*expm1(5*log1p(-projected)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = process_time()
    totals = production()
    holdout()
    costs(totals)
    print("CPU seconds", round(process_time()-start, 2))
