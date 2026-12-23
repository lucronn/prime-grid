"""Diffusion from (1,S) with exact modular return scores and fixed holdouts."""

from hashlib import sha256
from math import prod
from time import process_time

from proth_diffusion_fareylearn import (
    FIRST, LIMIT, SIZE, candidate, ctx, eligible, fmpz, forms, labels,
    np, prime_table, truth,
)
from proth_diffusion_fareywhole import points
from proth_diffusion_model import uniform_pmf

SPLITS = (
    ("Test", range(120, 144), (1 << 22) + (1 << 18)),
    ("Replication", range(160, 184), (1 << 23) + (1 << 19)),
)
K = 12
SEED = 2_026_121_706


def delta(m, h, p):
    r = m % p
    return p*(np.maximum(r-h, 0) + np.maximum(r+h-p, 0)) - r*r


def conic_table(p):
    """Assign each displacement with b != 0 to the unique residue of S."""
    a = np.tile(np.arange(p), p-1)
    b = np.repeat(np.arange(1, p), p)
    inverse = np.array([0] + [pow(2*j, -1, p) for j in range(1, p)])
    s = (-b-a*(29*a+1)*inverse[b]) % p
    # For b = 0 the two roots work for all S.
    a = np.concatenate((a, np.zeros(p, dtype=int), np.full(p, -pow(29, -1, p) % p)))
    b = np.concatenate((b, np.zeros(2*p, dtype=int)))
    s = np.concatenate((s, np.tile(np.arange(p), 2)))
    m = s*pow(4, -1, p) % p
    assert np.all(((1+58*a)**2+58*(s+2*b)**2-1-58*s*s) % p == 0)
    counts = np.bincount(s)
    base = p-int(fmpz(-58).jacobi(p))
    units = (1+58*np.arange(p)**2) % p != 0
    assert np.all(counts[units] == base)
    first = np.zeros(p, dtype=np.int64)
    second = np.zeros_like(first)
    left, right = delta(m, a, p), delta(2*m, b, p)
    np.add.at(first, s, 4*left+right)
    np.add.at(second, s, left*right)
    return counts, first, second


def controls(tables):
    """Check the finite walk by literal triangular weights and integer equality."""
    exact = modular = 0
    for L in range(2, 41):
        S = 4*L
        n = 1+58*S*S
        a = np.arange(1-L, L)[:, None]
        b = np.arange(1-2*L, 2*L)[None, :]
        weights = (L-abs(a))*(2*L-abs(b))
        assert weights.sum() == 4*L**4
        diff = (1+58*a)**2+58*(S+2*b)**2-n
        extra = int(weights[diff == 0].sum())-2*L*L
        assert (extra == 0) == bool(fmpz(n).is_prime())
        assert np.count_nonzero(diff == 0) == len(list(points(S)))
        exact += 1
        for p, table in tables.items():
            count, first, second = (int(row[S % p]) for row in table)
            measured = int(weights[diff % p == 0].sum())
            assert p*p*measured == 4*L**4*count+L*L*first+second
            modular += 1
    print("Exact, modular return controls", exact, modular)


def order_by_heat(u, group, tables):
    scores = np.zeros(len(group), dtype=np.int64)
    s = FIRST+6*group
    for p, (_, values, _) in tables.items():
        scores += values[s*pow(2, u, p) % p]
    return group[np.argsort(scores, kind="stable")]


def deeper_mask(u, offset, extra_rows):
    live = bytearray([1])*SIZE
    for p, b, c in extra_rows:
        for i in labels(p, b, c, u, FIRST+6*offset):
            if i < SIZE:
                live[i] = 0
    return np.frombuffer(live, dtype=np.uint8).astype(bool)


def rank(split, rows, extra_rows, primorial, tables, rng):
    name, exponents, offset = split
    groups = []
    digest = sha256()
    base_time = heat_time = sieve_time = 0
    for u in exponents:
        start = process_time()
        group = eligible(u, offset, rows, primorial)
        shuffled = rng.permutation(group)
        ready = process_time()
        heat = order_by_heat(u, group, tables)
        ranked = process_time()
        deeper = shuffled[deeper_mask(u, offset, extra_rows)[shuffled-offset]]
        done = process_time()
        assert len(deeper) >= K
        base_time += ready-start
        heat_time += ranked-ready
        sieve_time += done-ranked
        for order in (heat, shuffled, deeper):
            digest.update(np.asarray([u, len(order), *order], dtype="<u4").tobytes())
        groups.append((u, group, heat, shuffled, deeper))
    print(name, "base, heat, deeper CPU", base_time, heat_time, sieve_time)
    print(name, "SHA-256", digest.hexdigest(), flush=True)
    return groups


def report(name, groups, rng):
    pmf = np.ones(1)
    per_group = []
    total = prime = left = 0
    expect_deep = 0.
    lengths = []
    proof_seconds = check_seconds = 0.
    for u, group, heat, random, deep in groups:
        start = process_time()
        positive = truth(u, group)
        done = process_time()
        orders = heat, random, deep
        picks = np.array([order[:K] for order in orders])
        selected = positive[np.searchsorted(group, picks)]
        for t, expected in zip(picks.flat, selected.flat):
            assert bool(fmpz(candidate(u, t)).is_prime()) == expected
        checked = process_time()
        proof_seconds += done-start
        check_seconds += checked-done
        size, count = len(group), int(positive.sum())
        assert count == positive[np.searchsorted(group, deep)].sum()
        total += size
        prime += count
        left += len(deep)
        expect_deep += K*count/len(deep)
        lengths.extend(candidate(u, t).bit_length() for t in (group[0], group[-1]))
        pmf = np.convolve(pmf, uniform_pmf(size, count, K))
        per_group.append([*selected.sum(axis=1), K*count/size])
    assert abs(pmf.sum()-1) < 1e-12
    values = np.asarray(per_group)
    hit, shuffled, deeper, mean = values.sum(axis=0)
    assert abs(pmf @ np.arange(len(pmf))-mean) < 1e-9
    resampled = values[rng.integers(0, len(groups), (20_000, len(groups)))].sum(axis=1)
    ci = np.quantile(resampled[:, 0]/resampled[:, 3], [0.025, 0.975])
    print(name, "bits, number, prime, deeper survivors", min(lengths), max(lengths),
          total, prime, left)
    print("Picks, heat, shuffled, deeper, means", K*len(groups), hit, shuffled,
          deeper, mean, expect_deep)
    print("Recall, lift, bootstrap, upper tail, null interval", hit/prime, hit/mean,
          ci, pmf[int(hit):].sum(), np.searchsorted(pmf.cumsum(), [0.025, 0.975]))
    print("Proth with spot checks, independent selections CPU", proof_seconds, check_seconds)


def main():
    ctx.threads = 1
    start = process_time()
    small = prime_table(LIMIT)
    rows = [row for row in forms(LIMIT) if small[row[0]] == row[0]]
    primorial = fmpz.primorial_ui(LIMIT)
    prepared = process_time()
    tables = {p: conic_table(p) for p in range(5, 252, 2) if p != 29 and small[p] == p}
    assert sum(5*p**3 for p in tables) < 2**40
    print("Prime count, product bits", len(tables), prod(tables).bit_length())
    built = process_time()
    large = prime_table(2*LIMIT)
    more = [row for row in forms(2*LIMIT) if row[0] > LIMIT and large[row[0]] == row[0]]
    supplied = process_time()
    print("Setup CPU base, heat, extended sieve", prepared-start, built-prepared,
          supplied-built)
    controls(tables)
    streams = [np.random.default_rng(s) for s in np.random.SeedSequence(SEED).spawn(3)]
    batches = [rank(split, rows, more, primorial, tables, streams[0]) for split in SPLITS]
    for (name, _, _), groups, rng in zip(SPLITS, batches, streams[1:], strict=True):
        report(name, groups, rng)
    print("Internal CPU", process_time()-start)


if __name__ == "__main__":
    main()
