"""Bound the extra work of a capped low-tag probe with complete affine replay."""

from collections import Counter
from hashlib import sha256
from math import log, prod
from pathlib import Path
from random import Random
from struct import pack
from subprocess import run
from tempfile import TemporaryDirectory

import gmpy2 as mp
import numpy as np

import gfn_group_seeds as grouped
from gfn_strided_mask import ALL, START, STEP


ROOT = Path(__file__).resolve().parent
SIZE = 8192
CONTROL = (1375362613249, 43980666437633)
WIDTH = 2400


def sample():
    rng = Random(202612219878)
    wheel = mp.mpz(ALL)
    accepted = []
    raw = masked = 0
    while len(accepted) < SIZE:
        k = rng.randrange(START, 13 << 56)
        q = 1+k*STEP
        raw += 1
        if mp.gcd(q, wheel) != 1:
            continue
        masked += 1
        if mp.powmod(2, k << 23, q) == 1:
            accepted.append(k)
    print("Raw, unstruck, passed, position digest", raw, masked, len(accepted),
          sha256(np.array(accepted, dtype="<u8")).hexdigest())
    return accepted


def direct(k, x, y):
    q = 1+k*STEP
    powers = [int(mp.powmod(a, 1 << 23, q)) for a in x]
    powers.extend(-int(mp.powmod(16*b, -(1 << 23), q)) for b in y)
    return [(v << 87) % q for v in powers]


def compare(k, keys, results):
    low = [v % (1 << 31) for v in keys]
    affine = grouped.tags(k, keys)
    exact = Counter(keys[:WIDTH])
    count = sum(exact[v] for v in keys[WIDTH:])
    for arm, tags in enumerate((low, affine)):
        left = tags[:WIDTH]
        right = tags[WIDTH:]
        buckets = Counter(v % 2048 for v in left)
        probes = [buckets[v % 2048] for v in right]
        visits = [min(10, n) for n in probes]
        warp = sum(max(visits[i:i+32]) for i in range(0, WIDTH, 32))
        if arm:
            available = Counter(left)
            checks = sum(available[v] for v in right)
        else:
            # The capped search sees only the ten most recent insertions per bucket.
            chains = [[] for _ in range(2048)]
            for v in left:
                chains[v % 2048].append(v)
            checks = sum(chains[v % 2048][-10:].count(v) for v in right)
        expected = [sum(visits), warp, sum(n > 10 for n in probes), checks, arm*count]
        assert results[arm].tolist() == expected
    return count


def replay(jobs):
    plan, _, x, y = grouped.schedule()
    payload = bytearray(plan+pack("<16I", *grouped.trial.parameters()))
    fixtures = []
    for q in CONTROL:
        k = (q-1)//STEP
        assert q == 1+STEP*k
        keys = direct(k, x, y)
        fixtures.append((k, keys))
        payload += pack("<Q", k)
        for v in keys:
            payload += v.to_bytes(16, "little")
    audits = {i: direct(jobs[i], x, y) for i in (0, 4095, 4096, 8191)}
    for i, k in enumerate(jobs):
        if i in audits:
            payload += pack("<Q", k | (1 << 63))
            for v in audits[i]:
                payload += v.to_bytes(16, "little")
        else:
            payload += pack("<Q", k)
    with TemporaryDirectory() as directory:
        binary = Path(directory)/"guard"
        run(["clang++", "-std=c++17", "-O3", ROOT/"gfn_discovery_sign_guard.cpp",
             "-o", binary], timeout=20, check=True)
        data = run([binary], input=payload, stdout=-1, timeout=25, check=True).stdout
    results = np.frombuffer(data, dtype="<u4").reshape(len(jobs)+2, 2, 5)
    for i, (k, keys) in enumerate(fixtures):
        assert compare(k, keys, results[i]) == (42, 1)[i]
    print("Positive controls", results[:2].tolist())
    print("All counters digest including controls", sha256(data).hexdigest())
    for i, keys in audits.items():
        compare(jobs[i], keys, results[i+2])
    return results[2:].astype(np.int64)


def bound_difference(values, ceiling, maximum):
    """A true mean >= ceiling makes the expected evidence product at most one."""
    histogram = Counter(map(int, values))
    assert min(histogram) >= -maximum and max(histogram) <= maximum
    numerator = prod((maximum-v)**n for v, n in histogram.items())
    denominator = (maximum-ceiling)**len(values)
    exponent = log(numerator)-log(denominator) if numerator else float("-inf")
    print("Sum, range, ceiling, log evidence, pass", sum(map(int,values)), min(histogram),
          max(histogram), ceiling, exponent, numerator > 10**9*denominator)
    print("Histogram digest", sha256(repr(sorted(histogram.items())).encode()).hexdigest())


def summary(data):
    fast, reference = data[:, 0], data[:, 1]
    defer = (fast[:, 2] > 0) | (fast[:, 3] > 0)
    m = int(defer.sum())
    assert not np.any(reference[~defer, 4])
    for panel in (data[:4096], data[4096:], data):
        print("Panel, fast and affine (capped links, warp steps, deep, equal, hits)",
              len(panel), panel.sum(axis=0).tolist())
    print("Deferred, deep positions, matches, both", m, int((fast[:, 2]>0).sum()),
          int((fast[:, 3]>0).sum()), int(((fast[:, 2]>0) & (fast[:, 3]>0)).sum()))
    print("Affine counters charged again", reference[defer].sum(axis=0).tolist())
    # Exact likelihood ratio at the empirical rate versus 11 per 1,000.
    n = len(defer)
    numerator = (1000*m)**m * (1000*(n-m))**(n-m)
    denominator = (11*n)**m * (989*n)**(n-m)
    print("Replay log evidence, pass", log(numerator)-log(denominator),
          1000*m < 11*n and numerator > 10**9*denominator)
    delta = fast[:, :2] - reference[:, :2]*(~defer)[:, None]
    bound_difference(delta[:, 0], 100, 24000)
    bound_difference(delta[:, 1], 6, 750)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable verification")
    summary(replay(sample()))
