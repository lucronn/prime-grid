"""Test whether a pre-screen order score predicts survival at different primes."""

from hashlib import sha256
import gzip
from itertools import combinations, product
from math import log1p, prod
from time import process_time

import numpy as np

import gfn_bases as base
from gfn_phase_rank import certify, digest, select
from structure import primes_through, progression_primes


SEED = 20261221454
REPS = 9999


def odd_part(q):
    return (q-1)//((q-1) & -(q-1))


def penalty(r):
    return round((1 << 30)*log1p(1/(r-1))) if r > 1 else 0


def direct(d, s, j, moduli):
    score = 0
    for q in moduli:
        r = odd_part(q)
        if pow(int(d) << s, r << j, q) == q-1:
            assert r > 1
            score += penalty(r)
    return score


def toy(s, j, first):
    start = process_time()
    length = 1 << j
    qs = [q for q in primes_through(32768) if (q-1) % (2*length) == 0][:88]
    assert len(qs) == 88
    initial, extra = qs[:44], qs[44:]
    ds, residues = [], []
    for d in range(first, first+16384, 2):
        row = []
        for q in initial:
            value = pow(d << s, length, q)
            if value == q-1:
                break
            row.append(value)
        else:
            ds.append(d)
            residues.append(row)
    common = process_time()-start
    start = process_time()
    weights = [(q, odd_part(q), penalty(odd_part(q))) for q in initial]
    scores = [sum(w for value, (q, r, w) in zip(row, weights) if pow(value, r, q) == q-1)
              for row in residues]
    ranking = process_time()-start
    assert scores[:128] == [direct(d, s, j, initial) for d in ds[:128]]
    start = process_time()
    deeper = [all(pow(d << s, length, q) != q-1 for q in extra) for d in ds]
    deep_cost = process_time()-start
    print("Pilot, j, endpoints, common survivors, deeper", s, j, initial[-1], extra[-1], len(ds), sum(deeper))
    return evaluate(s, j, ds, scores, deeper, common, ranking, deep_cost)


def axis_product(values, axes, scale, q):
    """Reduce after each multiplication. All q here fit in uint32."""
    result = values[axes[:, 0]]*np.uint64(scale) % q
    for column in axes[:, 1:].T:
        result = result*values[column] % q
    return result


def axis_powers(primes, moduli, exponent):
    return [(np.array([pow(p, exponent, q) for p in primes], dtype=np.uint64),
             pow(2, base.SHIFT*exponent, q)) for q in moduli]


def panel(axes, moduli, tables, permutation=None):
    score = np.zeros(len(axes), dtype=np.int64)
    for q, (values, shift) in zip(moduli, tables, strict=True):
        r = odd_part(q)
        sector = np.array([pow(int(x), r, q) for x in values], dtype=np.uint64)
        if permutation is not None:
            sector = sector[permutation]
        x = axis_product(sector, axes, pow(shift, r, q), q)
        score += penalty(r)*(x == q-1)
    return score


def rank(rows, maximum):
    basis = {}
    for value in rows:
        x = int(value)
        while x:
            pivot = x.bit_length()
            if pivot not in basis:
                basis[pivot] = x
                break
            x ^= basis[pivot]
        if len(basis) == maximum:
            break
    return len(basis)


def fingerprints(primes, axes, moduli):
    words = np.zeros(len(primes), dtype=np.uint64)
    for bit, q in enumerate(moduli):
        for i, p in enumerate(primes):
            sign = pow(q, (p-1)//2, p)
            assert sign in (1, p-1)
            assert (sign == p-1) == (pow(p, (q-1)//2, q) == q-1)
            words[i] |= np.uint64((sign != 1) << bit)
    signatures = np.bitwise_xor.reduce(words[axes], axis=1)
    for width in (16, 24, 30, 31, 32, 44):
        _, multiplicity = np.unique(signatures % (1 << width), return_counts=True)
        print("Fingerprint bits, distinct, max multiplicity", width, len(multiplicity), max(multiplicity))
    masks = [1 << i for i in range(len(primes))]
    origin = sum(masks[i] for i in axes[0])
    incidence = (origin ^ sum(masks[i] for i in group) for group in axes)
    print("Difference ranks, incidence and signatures", rank(incidence, len(primes)-1),
          rank(signatures ^ signatures[0], len(moduli)))
    small = list(combinations(range(7), 4))
    matrix = np.array([[prod(signs[i] for i in row) for row in small]
                       for signs in product((-1, 1), repeat=7)])
    assert not matrix.sum(axis=0).any()
    assert np.array_equal(matrix.T @ matrix, len(matrix)*np.eye(len(small), dtype=int))


def archive():
    start = process_time()
    primes, rows = base.screen.fixed()
    ds = np.array([row[0] for row in rows])
    axes = np.array([row[1:] for row in rows])
    assert digest(ds) == "d59b951f20c09efbe09d0895bb3eb063f768690128bc1b3b9e83dc9cf8d3828c"
    assert np.array_equal(np.prod(np.asarray(primes)[axes], axis=1), ds)
    moduli = progression_primes(2*base.L, 1 << 32)
    assert len(moduli) == 44 and len(primes) == 160
    tables = axis_powers(primes, moduli, base.L)
    live = np.ones(len(ds), dtype=bool)
    for q, (values, scale) in zip(moduli, tables, strict=True):
        live &= axis_product(values, axes, scale, q) != q-1
    eligible = ds[live]
    indices = axes[live]
    common = process_time()-start
    start = process_time()
    scores = panel(indices, moduli, tables)
    ranking = process_time()-start
    assert all(scores[i] == direct(d, 53, 22, moduli) for i, d in enumerate(eligible[:128]))
    fingerprints(primes, axes, moduli)
    start = process_time()
    raw = gzip.decompress((base.NORMAL/"fixed.u32le.gz").read_bytes())
    assert sha256(raw).hexdigest() == "46f4924e9e5fee285ea1d3271beeb90daa3f54c77389e94bb90e1b0ddfbc1b70"
    marks = np.frombuffer(raw, dtype="<u4")
    assert np.array_equal(live, (marks == 0) | (marks >= 1 << 9))
    strikes = marks[live]
    deeper = (strikes == 0) | (strikes >= 1 << 17)
    deep_cost = process_time()-start
    for d, k in zip(ds[marks != 0], marks[marks != 0], strict=True):
        q = 1+(int(k) << 23)
        assert q < 1 << 44 and pow(int(d) << 53, base.L, q) == q-1
    print("Physical, live, deeper, rechecked", len(eligible), deeper.sum(), np.count_nonzero(marks))
    return evaluate(53, 22, eligible, scores, deeper, common, ranking, deep_cost,
                    (indices, moduli, tables, strikes))


def deletion_range(strata, axes, flags, chosen):
    """Remove one prime axis everywhere, retaining the previously chosen rows."""
    groups = int(strata[-1])+1
    width = int(axes.max())+1
    buckets = (axes+width*strata[:, None]).ravel()

    def retained(weights):
        full = np.bincount(strata, weights)
        dropped = np.bincount(buckets, np.repeat(weights, 4), minlength=width*groups)
        return full-dropped.reshape(groups, width).T

    sizes = retained(np.ones(len(flags)))
    assert sizes.min() > 0
    observed = retained(flags*chosen).sum(axis=1)
    expected = (retained(flags)*retained(chosen)/sizes).sum(axis=1)
    ratios = observed/expected
    print("Axis deletion range, above one", ratios.min(), ratios.max(), sum(ratios > 1))
    return ratios.min()


def evaluate(s, j, ds, scores, deeper, common, ranking, deep_cost, physical=None):
    start = process_time()
    rng = np.random.default_rng(SEED+j)
    ties = rng.random(len(ds))
    strata = np.arange(len(ds))//256
    if 0 < len(ds) % 256 < 128:
        strata[strata == strata[-1]] -= 1
    sizes = np.bincount(strata)
    groups = np.split(np.arange(len(ds)), np.cumsum(sizes)[:-1])
    quota = 3*sizes//10
    common += process_time()-start
    start = process_time()
    ordered = [group[np.argsort(ties[group])] for group in groups]
    tie_sort = process_time()-start
    ranked = select(np.asarray(scores), ordered, quota)
    ranking += process_time()-start
    start = process_time()
    control = select(ties, groups, quota)
    arms = [("ranked", ranked, ranking), ("random", control, process_time()-start)]
    start = process_time()
    screened = select(np.where(deeper, ties, np.inf), groups, quota)
    arms.append(("deeper", screened, deep_cost+process_time()-start))
    start = process_time()
    size = select(np.asarray(ds), groups, quota)
    arms.append(("size", size, process_time()-start))
    if physical is not None:
        axes, moduli, tables, strikes = physical
        start = process_time()
        fake = panel(axes, moduli, tables, rng.permutation(160))
        permuted = select(fake, ordered, quota)
        arms.append(("permuted", permuted, tie_sort+process_time()-start))
        flags = (strikes == 0).astype(int)
        work = np.zeros(len(ds))
    else:
        flags, work = certify(ds, s, j)
    assert np.all(np.asarray(deeper)[flags == 1])
    assert ranked.sum() == quota.sum()
    successes = np.bincount(strata, weights=flags).astype(int)
    hits = np.bincount(strata, weights=ranked*flags)
    expected = successes*quota/sizes
    null = rng.hypergeometric(successes, sizes-successes, quota, size=(REPS, len(sizes))).sum(axis=1)
    prob = (1+np.count_nonzero(null >= hits.sum()))/(1+REPS)
    draws = rng.integers(0, len(sizes), (REPS, len(sizes)))
    lower, upper = np.quantile(hits[draws].sum(axis=1)/expected[draws].sum(axis=1), [.025, .975])
    lift = hits.sum()/expected.sum()
    print("Groups, positives, expected, lift, interval, p, shuffled range",
          len(sizes), flags.sum(), expected.sum(), lift, lower, upper, prob, np.quantile(null, [.025, .975]))
    print("Selection SHA256, common s", digest(np.asarray(ds)[ranked]), common)
    for name, selected, cost in arms:
        found = sum(flags[selected])
        total = common+cost+work[selected].sum()
        print(name, "slots, hits, recall, missed, extra, charged, per hit, discarded",
              selected.sum(), found, found/flags.sum(), flags.sum()-found, cost, total,
              total/found if found else None, work[~selected].sum())
    gate = lower > 1 and prob < .025
    if physical is not None:
        minimum = deletion_range(strata, axes, flags, ranked)
        return gate and lift >= 1.02 and minimum > 1 and hits.sum() > flags[permuted].sum()
    return gate and lift >= 1.10 and hits.sum() >= flags[screened].sum()


if __name__ == "__main__":
    primary = toy(22, 4, 32_769)
    transfer = toy(24, 5, 49_153)
    proxy = archive()
    print("Gates", primary, transfer, proxy)
