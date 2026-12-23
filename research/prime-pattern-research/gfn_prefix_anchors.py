"""Frozen quadratic ranking on the small powers of the literal witness."""

from dataclasses import dataclass
from hashlib import sha256
from itertools import combinations
from math import gcd, prod
from time import process_time_ns as clock

from gmpy2 import jacobi, powmod
import numpy as np

from gfn_witness_rank import PRIMES, STRATA, WIDTH, select


ANCHORS = tuple(3**t - 1 for t in range(1, 28))
ODD = tuple(a // (a & -a) for a in ANCHORS)
PRODUCT = prod(ODD)
PAIRS = np.triu_indices(len(ANCHORS), k=1)


@dataclass
class Panel:
    cores: list
    strata: np.ndarray
    signs: np.ndarray
    degree: int
    shift: int
    screen_ns: int
    feature_ns: int


def symbols(base, degree):
    # N=1 mod 8, so two has sign +1 and quadratic reciprocity has no flip.
    return [1 if q == 1 else jacobi(pow(base, degree, q) + 1, q) for q in ODD]


def physical_support():
    """Check the local sign support on the complete physical residue classes."""
    from flint import fmpz
    from gfn_prefix_relation import insert

    columns = {}
    for index, odd in enumerate(ODD):
        factors = [(int(q), int(power)) for q, power in fmpz(odd).factor()]
        assert prod(q**power for q, power in factors) == odd
        for q, power in factors:
            assert fmpz(q).is_prime() and (q - 1) % 128
            columns[q] = columns.get(q, 0) | ((power % 2) << index)
    assert len(columns) == 35
    for require_unit in (False, True):
        constant = 0
        pivots = {}
        for q, column in columns.items():
            values = {jacobi(pow(b, 1 << 23, q) + 1, q)
                      for b in range(int(require_unit), min(8, q))}
            if values == {-1, 1}:
                insert(pivots, column)
            else:
                assert q in (17, 193) or (q == 5 and require_unit)
                assert values == ({-1} if q == 5 else {1})
                if q == 5:
                    constant ^= column
        laws = [1, 2, 16, (1 << 7) | (1 << 15)]
        if require_unit:
            laws.append(8)
        assert len(pivots) + len(laws) == len(ANCHORS)
        for mask in laws:
            assert all((row & mask).bit_count() % 2 == 0 for row in pivots.values())
            assert (constant & mask).bit_count() % 2 == int(mask == 8)
        print("Local base units required, dimension, support", require_unit,
              len(pivots), 1 << len(pivots))


def panel(shift, degree):
    start = clock()
    first = (1 << (shift - 1)) + 1
    small = [q for q in PRIMES if q <= 257 and (q - 1) % (2 * degree) == 0]
    coarse = [d for d in range(first, first + 2 * WIDTH * STRATA, 2)
              if d % 3 and all(pow(d << shift, degree, q) != q - 1 for q in small)]
    cores = [d for d in coarse if gcd(pow(d << shift, degree, PRODUCT) + 1, PRODUCT) == 1]
    strata = (np.array(cores) - first) // (2 * WIDTH)
    screen = clock() - start
    start = clock()
    signs = np.array([symbols(d << shift, degree) for d in cores], dtype=np.int8)
    feature = clock() - start
    assert np.all(np.abs(signs) == 1) and cores[-1] < 1 << shift
    print("Shift, level, survivors before/after common anchor gcd, screen and signs seconds",
          shift, degree, len(coarse), len(cores), screen / 1e9, feature / 1e9)
    return Panel(cores, strata, signs, degree, shift, screen, feature)


def check_edges(n, h, signs):
    prefixes = [h >> (h.bit_length() - i) for i in range(1, 6)]
    states = [pow(3, prefix, n) for prefix in prefixes]
    total = 0
    for a, b in combinations(range(5), 2):
        gap = prefixes[b] - prefixes[a]
        common = (-1)**prefixes[a]
        minus = jacobi(states[b] - states[a], n)
        plus = jacobi(states[b] + states[a], n)
        if gap <= len(signs):
            assert common * minus == signs[gap - 1]
            total += 1
        if 2 * gap <= len(signs):
            assert minus * plus == signs[2 * gap - 1]
            total += 1
    return total


def labels(data, edges):
    flags = np.zeros(len(data.cores), dtype=np.int64)
    work = np.zeros_like(flags)
    tests = replay = audits = 0
    counts = [0, 0]
    for i, d in enumerate(data.cores):
        start = clock()
        n = (d << data.shift)**data.degree + 1
        assert n % 24 == 17 and (1 << (2 * data.shift * data.degree)) > n
        flags[i] = powmod(3, (n - 1) // 2, n) == n - 1
        power = clock() - start
        tests += power
        start = clock()
        if flags[i]:
            assert pow(3, (n - 1) // 2, n) == n - 1
        extra = clock() - start
        work[i] = power + extra
        replay += extra
        start = clock()
        assert [jacobi(a, n) for a in ANCHORS] == data.signs[i].tolist()
        if edges:
            counts[flags[i]] += check_edges(n, d**data.degree, data.signs[i])
        audits += clock() - start
    digest = sha256(np.column_stack((data.cores, flags)).astype("<u4").tobytes()).hexdigest()
    print("Primes, power, independent replay, audit seconds, edge counts composite/prime, digest",
          flags.sum(), tests / 1e9, replay / 1e9, audits / 1e9, counts, digest)
    return flags, work


def features(signs):
    interactions = signs[:, PAIRS[0]] * signs[:, PAIRS[1]]
    return np.column_stack((signs, interactions)).astype(np.float64)


def train():
    data = panel(22, 4)
    flags, work = labels(data, False)
    start = clock()
    matrix = features(data.signs)
    center = matrix.mean(axis=0)
    matrix -= center
    gram = matrix.T @ matrix + len(matrix) * np.eye(matrix.shape[1])
    weights = np.linalg.solve(gram, matrix.T @ (flags - flags.mean()))
    price = data.screen_ns + data.feature_ns + work.sum() + clock() - start
    weights.flags.writeable = center.flags.writeable = False
    print("Training cost seconds, columns", price / 1e9, len(weights))
    return center, weights, price


def evaluate(shift, degree, model):
    center, weights, fit = model
    data = panel(shift, degree)
    start = clock()
    groups = [np.flatnonzero(data.strata == i) for i in range(STRATA)]
    sizes = np.array(list(map(len, groups)))
    quota = sizes // 10
    rng = np.random.default_rng(20261221819 + degree)
    tie = rng.random(len(data.cores))
    common = data.screen_ns + clock() - start
    start = clock()
    random = select(tie, groups, quota)
    baseline = clock() - start
    start = clock()
    ordered = [group[np.argsort(tie[group])] for group in groups]
    scores = (features(data.signs) - center) @ weights
    ranked = select(-np.round(scores, 12), ordered, quota)
    ranking = data.feature_ns + clock() - start
    start = clock()
    extra = [q for q in PRIMES if q > 257 and (q - 1) % (2 * degree) == 0]
    survive = [all(pow(d << shift, degree, q) != q - 1 for q in extra) for d in data.cores]
    deeper = select(np.where(survive, tie, np.inf), groups, quota)
    extending = clock() - start
    assert ranked.sum() == random.sum() == quota.sum()
    assert deeper.sum() <= quota.sum()

    flags, work = labels(data, True)
    assert np.all(np.array(survive)[flags == 1])
    positives = np.bincount(data.strata, weights=flags, minlength=STRATA).astype(int)
    hits = np.bincount(data.strata, weights=flags * ranked, minlength=STRATA)
    expected = positives * quota / sizes
    null = rng.hypergeometric(positives, sizes - positives, quota, size=(1999, STRATA))
    p = (1 + np.count_nonzero(null.sum(axis=1) >= hits.sum())) / 2000
    blocks = rng.integers(0, STRATA, size=(3999, STRATA))
    draws = hits[blocks].sum(axis=1) / expected[blocks].sum(axis=1)
    low, high = np.quantile(draws, [.025, .975])
    lift = hits.sum() / expected.sum()
    print("Expected, lift, 95% interval, p, unfilled", expected.sum(), lift,
          low, high, p, quota.sum() - deeper.sum())
    rates = []
    for name, chosen, overhead, training in (("rank", ranked, ranking, fit),
                                             ("random", random, baseline, 0),
                                             ("deeper", deeper, extending, 0)):
        count = flags[chosen].sum()
        cost = (common + overhead + work[chosen].sum() + training) / 1e9
        rates.append(count / cost)
        print(name, "quota, hits, recall, missed, overhead, selected cost with training, discarded, hits/s",
              chosen.sum(), count, count / flags.sum(), flags.sum() - count,
              overhead / 1e9, cost, work[~chosen].sum() / 1e9, rates[-1])
    return (lift >= 1.10 and low > 1 and p < .025 and hits.sum() >= flags[deeper].sum()
            and rates[0] > max(rates[1:]))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    assert max(ANCHORS) < 1 << 44
    physical_support()
    frozen = train()
    results = [evaluate(s, degree, frozen) for s, degree in ((23, 8), (24, 16))]
    print("Pass both", all(results))
