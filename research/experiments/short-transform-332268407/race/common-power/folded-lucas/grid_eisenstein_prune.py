"""Trim the shared Eisenstein selector by numerator support or grouped terminal powers."""
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from math import gcd, lcm, prod
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz
from gmpy2 import gcd as mp_gcd, mpz

from grid_eisenstein_address import MOD, SLOTS, SMALL, TABLE_DIGEST, pack, projected_labels
from grid_eisenstein_angles import B, coordinates, parameters
from grid_eisenstein_monomial import four
from grid_eisenstein_slice import prime_range
from grid_eisenstein_validate import SOURCE, WITNESS_DIGEST
from grid_eisenstein_wheel import M, build

INDIVIDUAL = 4_760_157
TWO_HIT = 5_421_779
LIMIT = 2*B
SCALE = 256
LIGHT_DIGEST = "c6ae531a449777c23c6d7fc62b05601153ae192b50f0bbbe3df3b9b78a2857f0"


def selector(y, modulus):
    return mp_gcd(modulus, y*y+y+1)


def reduced():
    """Compute actual gcds on every subset of three reduced grids."""
    split = [7, 13, 19]
    points = [pt for r, s in combinations(split, 2) for pt in four(r, s)]
    a_lcm = lcm(*(i for i in range(1, 39) if gcd(i, 6) == 1))
    u = 3**144
    counts = Counter()
    for factor in (1, 19, 311):
        k = a_lcm*a_lcm*factor
        assert u > 4*k*k+1
        z = u*k
        t = z*(z+1)
        labels = [mpz(1+t*a*a//d) for a, _, d in points]
        primes = [bool(fmpz(int(n)).is_prime()) for n in labels]
        common = prod(labels)
        half = pow(mpz(2), t//6, common)
        y = half*half % common
        full = pow(mpz(2), a_lcm*a_lcm*t//3, common)
        powers = {}
        for mask in range(1 << len(points)):
            rows = [i for i in range(len(points)) if mask >> i & 1]
            hits = [i for i in rows if primes[i]]
            counts[len(hits)] += 1
            modulus = prod(labels[i] for i in rows)
            expected = prod(labels[i] for i in hits)
            groups = defaultdict(list)
            for i in rows:
                groups[points[i][0]].append(labels[i])
            v = lcm(*groups)
            if v not in powers:
                powers[v] = pow(y, v*v, common)
            assert selector(full % modulus, modulus) == expected
            assert selector(powers[v] % modulus, modulus) == expected
            selected = signed = 1
            for a, group in groups.items():
                block = prod(group)
                selected *= selector(pow(y % block, a*a, block), block)
                root = pow(half % block, a*a, block)
                plus = prod(n for n in group if n % 8 in (1, 7))
                signed *= selector(root, plus)*selector(-root, block//plus)
            assert selected == signed == expected
            common_d = gcd(*(points[i][2] for i in rows))
            if rows:
                assert lcm(*((labels[i]-1)//3 for i in rows)) == v*v*t//(3*common_d)
    assert counts == {0: 7168, 1: 4096, 2: 1024}
    print("Reduced batches by prime count", dict(counts))


def levels():
    """Largest prime power dividing each allowed numerator and its base prime."""
    level = np.ones(LIMIT+1, dtype=np.uint32)
    powers = {}
    for p in prime_range(5, LIMIT):
        q = p
        while q <= LIMIT:
            powers[q] = p
            level[q::q] = np.maximum(level[q::q], q)
            q *= p
    return level, powers


def populations(split, x, y, t, level):
    records = np.memmap(SOURCE, mode="r", dtype="<u4").reshape(-1, 3)
    assert sha256(records).hexdigest() == WITNESS_DIGEST
    excluded = np.unique(pack(records[:, 0], records[:, 1]))
    assert len(excluded) == 780_641
    biggest = np.zeros(SLOTS, dtype=np.uint32)
    missing = np.iinfo(np.uint64).max
    light = np.full(SLOTS, missing, dtype=np.uint64)
    raw = np.zeros(LIMIT+1, dtype=np.int64)
    for start in range(1, len(split), 64):
        stop = min(start+64, len(split))
        i, j = np.nonzero(np.arange(stop)[None, :] < np.arange(start, stop)[:, None])
        i += start
        d = split[i]*split[j]
        for sign, unit in product((-1, 1), repeat=2):
            a, b = coordinates(x, y, i, j, sign, unit)
            words = pack(a, b)
            keys = np.minimum(np.searchsorted(excluded, words), len(excluded)-1)
            keep = excluded[keys] != words
            tags = projected_labels(a, d, t)[keep] >> 2
            np.maximum.at(biggest, tags, words[keep])
            score = (level[a[keep]].astype(np.uint64) << 32) | words[keep]
            np.minimum.at(light, tags, score)
            raw += np.bincount(a[keep], minlength=LIMIT+1)
    assert raw.sum() == 20_455_003
    biggest[0] = biggest[SMALL] = 0
    light[0] = light[SMALL] = missing
    assert sha256(biggest.astype("<u4", copy=False)).hexdigest() == TABLE_DIGEST
    assert np.array_equal(biggest == 0, light == missing)
    light[light == missing] = 0
    chosen = light.astype(np.uint32)
    assert sha256(chosen.astype("<u4", copy=False)).hexdigest() == LIGHT_DIGEST
    print("Lower-threshold table digest", LIGHT_DIGEST)

    def histogram(words):
        a = (words[words != 0] >> 16)*2+1
        return np.bincount(a, minlength=LIMIT+1)

    return raw, histogram(biggest), histogram(chosen)


def bound_and_choice(hist, level, powers, count):
    """Relax each numerator to just its largest prime-power requirement."""
    weights = np.bincount(level, weights=hist, minlength=LIMIT+1).astype(np.int64)
    assert weights.sum() == hist.sum()
    # Integer flooring keeps the lower bound conservative even before relaxation.
    costs = {p: (p**SCALE).bit_length()-1 for p in set(powers.values())}
    order = sorted((q for q in powers if weights[q]),
                   key=lambda q: (Fraction(costs[powers[q]], int(weights[q])), powers[q], q))
    remaining = count-int(weights[1])
    chosen = np.zeros(LIMIT+1, dtype=bool)
    chosen[1] = True
    lower = 0
    for q in order:
        chosen[q] = True
        charge = costs[powers[q]]
        gain = int(weights[q])
        if gain >= remaining:
            lower += charge*remaining//gain
            break
        lower += charge
        remaining -= gain
    # Complete the chosen buckets with every prime power needed by their a's.
    active = (hist > 0) & chosen[level]
    v = prod(p for q, p in powers.items() if active[q::q].any())
    selected = np.ones(LIMIT+1, dtype=bool)
    for q in powers:
        if v % q:
            selected[q::q] = False
    assert hist[selected].sum() >= count
    assert all(v % int(a) == 0 for a in np.flatnonzero(active))
    return lower, v, int(hist[selected].sum())


def full_grid():
    a_lcm, split, x, y, _ = parameters()
    f, _, _ = build()
    k = int(f*a_lcm*a_lcm)
    rz = k % MOD*pow(3, M, MOD) % MOD
    t = rz*(rz+1) % MOD
    assert t == 429174
    z = arb(3)**M * arb(k)
    log2 = arb(2).log()
    log_e = (z*(z+1)/3).log()/log2

    def length(v):
        value = log_e + 2*arb(v).log()/log2
        return int(value.floor().unique_fmpz())+1

    assert length(a_lcm) == 332_571_022 and length(1) == 332_192_841
    assert 100_000_000*arb(10).log()-arb(6).log() > 332_192_806*log2
    print("Full exponent, grouped prefix and signed prefix bits", length(a_lcm),
          length(1), length(1)-1)
    level, powers = levels()
    raw, fixed, light = populations(split, x, y, t, level)
    for name, histogram, n, expected in [
        ("Raw", raw, INDIVIDUAL, (257, 4_777_349, 332_193_550)),
        ("Fixed", fixed, TWO_HIT, (11093, 5_422_269, 332_224_809)),
        ("Retagged", light, TWO_HIT, (757, 5_423_775, 332_194_995)),
    ]:
        cumulative = np.bincount(level, weights=histogram).astype(np.int64).cumsum()
        cutoff = int(np.searchsorted(cumulative, n))
        v = prod(p for q, p in powers.items() if q <= cutoff)
        assert (cutoff, cumulative[cutoff], length(v)) == expected
        print(name, "threshold, prior count, count, bits V and E", cutoff,
              cumulative[cutoff-1], cumulative[cutoff], v.bit_length(), length(v))
        lower, choice, count = bound_and_choice(histogram, level, powers, n)
        if choice > v:
            choice, count = v, int(cumulative[cutoff])
        print(name, "lower log2 V, achieved log2 V, count and bits E",
              lower/SCALE, float(arb(choice).log()/log2), count, length(choice))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = process_time()
    with ctx.workprec(144):
        reduced()
        full_grid()
    print("CPU seconds", process_time()-start)
