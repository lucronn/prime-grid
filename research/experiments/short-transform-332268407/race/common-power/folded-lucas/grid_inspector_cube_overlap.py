"""Limits on trial primes that can strike two or more 27-bit addresses."""

import resource
from math import comb, isqrt, prod
from time import process_time

import numpy as np
from flint import arb, ctx

from grid_inspector_cube_directions import END
from grid_inspector_prune import prime_list
from grid_inspector_signedsmall import masks, value
from grid_inspector_union import VARIABLE, K

LIVE = 35_852_234
DIM = len(VARIABLE)
MAXIMUM = [prod(sorted(VARIABLE, reverse=True)[:i]) for i in range(DIM + 1)]
SCALE = 1 << 54
CROSSOVER = 8_000_000_000


def reciprocal_sum(limit):
    """Bound sum(1/p, p = 1 mod 8) through limit with a floor-quotient sieve."""
    root = isqrt(limit)
    large = limit // np.arange(1, limit // (root + 1) + 1, dtype=np.int64)
    xs = np.concatenate((large, np.arange(root, 0, -1, dtype=np.int64)))
    length = len(xs)
    direct = min(1_000_000, limit)
    stop = limit // (direct + 1)
    # Slots hold [lower, -upper] so signed floor division always rounds outwards.
    bounds = np.empty((4, 2, length), dtype=np.int64)
    for i, r in enumerate((1, 3, 5, 7)):
        first = r if r != 1 else 9
        terms = np.arange(first, direct + 1, 8, dtype=np.int64)
        sums = np.concatenate(([0], np.cumsum(SCALE // terms)))
        size = np.maximum(0, (xs[stop:] - first) // 8 + 1)
        bounds[i, 0, stop:] = sums[size]
        bounds[i, 1, stop:] = -sums[size] - size
        offset = arb(first) / 8
        baseline = offset.digamma()
        for j in range(stop):
            count = (int(xs[j]) - first) // 8 + 1
            total = ((offset + count).digamma() - baseline) * (SCALE // 8)
            floor = int(total.floor().unique_fmpz())
            bounds[i, 0, j] = floor
            bounds[i, 1, j] = -floor - 1

    prime = np.ones(root + 1, dtype=bool)
    for p in range(3, root + 1, 2):
        if not prime[p]:
            continue
        prime[p * p :: p] = False
        count = limit // (p * p) if p * p > root else length - p * p + 1
        quotient = xs[:count] // p
        src = np.where(quotient > root, limit // quotient - 1, length - quotient)
        previous = bounds[:, ::-1, length - p + 1, None]
        delta = np.take(bounds, src, axis=2) + previous
        # Multiplication by p modulo eight permutes odd residues by XOR.
        indices = np.arange(4) ^ ((p % 8) // 2)
        bounds[:, :, :count] += delta[indices, ::-1] // p
    lo, hi = int(bounds[0, 0, 0]), -int(bounds[0, 1, 0])
    assert lo <= hi and hi - lo < SCALE // 1_000_000_000
    return arb(lo, hi - lo) / SCALE


def max_budget():
    stripped_bits = [(u**4 // (17 << (K + 2))).bit_length() for u in MAXIMUM]
    maximum = 0
    for size in range(DIM + 1):
        counts = [0] * (DIM + 1)
        for j in range(size + 1):
            for k in range(DIM - size + 1):
                counts[max(j, k)] += comb(size, j) * comb(DIM - size, k)
        remaining = LIVE - 1
        budget = 0
        for d in range(DIM, 0, -1):
            take = min(counts[d], remaining)
            budget += take * stripped_bits[d]
            remaining -= take
        assert remaining == 0
        maximum = max(maximum, budget)
    return maximum


def log_multiplier(budget, small):
    # Every eligible direction through X has combined log weight above budget.
    total = arb(budget) * arb(2).log()
    w = arb(CROSSOVER)
    x = (total * 401 / 100 + 200_000_000).ceil().unique_fmpz()
    x = arb(x)
    assert x >= w
    epsilon = 1 / (210 * w.log())
    assert x * (1 - epsilon) / 4 - arb(END) * arb(END).log() > total
    tail = (1 + epsilon) * (x.log() / w.log()).log() + 2 * epsilon / w.log()
    ceiling = (4 * small + tail) * END / (END - 5)
    print("Cutoff and density ceiling", int(x.unique_fmpz()), ceiling.exp().str(13))
    return ceiling


def layer_bound(n, w, d):
    # Shorten on the most frequent bit until two masks cannot coexist.
    w = min(w, n - w)
    if w < d:
        return 1
    best = n * layer_bound(n - 1, w - 1, d) // w
    if n * d > w * (n - w):
        best = min(best, n * d // (n * d - w * (n - w)))
    return best


def code_bound(d):
    if d > DIM:
        return 1
    if d > DIM // 2:
        return 2
    return 2 + sum(layer_bound(DIM, w, d) for w in range(d, DIM - d + 1))


def envelope(bits):
    best = LIVE
    for classes in (1, 2, 4):
        d = 1
        while d <= DIM:
            u, v = MAXIMUM[d], MAXIMUM[min(d, DIM - d)]
            upper = {1: (u * u + v * v) // 2, 2: (u + v) // 2, 4: (u - 1) // (17 << K)}[
                classes
            ]
            if upper >= (1 << bits):
                break
            d += 1
        best = min(best, classes * code_bound(d))
    return best


def audit_directions():
    """Check disjoint relations from full addresses against actual trial hits."""
    cases = 0
    signs = set()
    for p in (2_277_481, END):
        assert p % 8 == 1
        hits = list(masks(p, 1))
        assert len(set(hits)) == len(hits) > 1
        a = hits[0]
        for b in hits[1:]:
            assert value(b, p) == value(a, p) == 0
            u = prod(r for i, r in enumerate(VARIABLE) if (a & ~b) >> i & 1)
            v = prod(r for i, r in enumerate(VARIABLE) if (b & ~a) >> i & 1)
            d = max((a & ~b).bit_count(), (b & ~a).bit_count())
            assert u != v and max(u, v) <= MAXIMUM[d]
            assert min(u, v) <= MAXIMUM[min(d, DIM - d)]
            assert (u - v) % (17 << K) == 0
            x, y = u % p, v % p
            relations = ((x - y) % p == 0, (x + y) % p == 0, (x * x + y * y) % p == 0)
            assert sum(relations) == 1
            signs.add(relations.index(True))
            cases += 1
    assert signs == {0, 1, 2}
    print("Checked address relations", cases)


def audit_reciprocals():
    direct = arb(0)
    for p in prime_list(END):
        if p % 8 == 1:
            direct += arb(1) / p
    assert reciprocal_sum(END).contains(direct)
    interval = reciprocal_sum(CROSSOVER) - direct
    print("Reciprocal sum in range", interval)
    return interval


def main():
    ctx.threads = 1
    ctx.prec = 96
    resource.setrlimit(resource.RLIMIT_CPU, (4, 5))
    start = process_time()
    audit_directions()
    assert DIM == 27 and K == 2220 and END == 2_279_113
    limits = {
        5000: 513736,
        10000: 6200,
        12000: 696,
        15000: 232,
        20000: 64,
        23000: 28,
        28000: 8,
        29567: 4,
        59133: 2,
        122049: 1,
    }
    for bits, count in limits.items():
        assert envelope(bits) == count
    print("Address ceilings", limits)
    budget = max_budget()
    assert budget == 5_347_506_477_301
    interval = audit_reciprocals()
    ceilings = {
        2: 2071609,
        4: 1996557,
        16: 1886618,
        64: 1788624,
        256: 1693288,
        1024: 1599085,
    }
    for size, millionths in ceilings.items():
        gain = log_multiplier(arb(budget) / (size - 1), interval).exp()
        assert gain * 10**6 < millionths
    rate = -(-arb(2).log() / 6125359).expm1() * ceilings[2] / 10**6
    tests = -arb(2).log() / (1 - rate).log()
    years = tests * 332192818 * arb("27.401922131") / (4096 * 31536000)
    assert tests > 2956812 and years > 208366
    print("Optimistic crossings", tests.str(12), years.str(12))
    print("CPU seconds", process_time() - start)


if __name__ == "__main__":
    main()
