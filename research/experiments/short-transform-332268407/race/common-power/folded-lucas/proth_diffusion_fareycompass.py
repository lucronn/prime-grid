"""Denoise order-four characters of 1 + sqrt(-58) S on disjoint exponents."""

from fractions import Fraction
from hashlib import sha256
from time import process_time

from proth_diffusion_fareylearn import (
    FIRST, LIMIT, TRAIN, candidate, ctx, eligible, fmpz, forms, np, prime_table, truth,
)
from proth_diffusion_fareyheat import K, deeper_mask, report

SPLITS = (
    ("Test", range(200, 216), (1 << 23)+(1 << 21)+(1 << 17)),
    ("Replication", range(288, 304), (1 << 25)+(1 << 22)+(1 << 19)),
)
SEED = 2_026_121_761
CHANNELS = 10
SPACE = 4**CHANNELS
KERNEL = np.array([19, 6, 1, 6], dtype=np.int64)


def phase_table(p, d):
    """Evaluate the fourth-order character for each admissible S modulo p."""
    def multiply(x, y):
        a, b = x
        c, e = y
        return (a*c-58*b*e) % p, (a*e+b*c) % p

    one, minus = (1, 0), (p-1, 0)
    values = {}
    for s in range(p):
        n = (1+58*s*s) % p
        if not n:
            continue
        inv = pow(n, -1, p)
        base = (1-58*s*s)*inv % p, 2*s*inv % p
        phase = one
        for _ in range(d//4):
            phase = multiply(phase, base)
        assert multiply(phase, phase) == (pow(n, (p-1)//2, p), 0)
        values[s] = phase
    first, third = sorted(set(values.values())-{one, minus})
    roots = [one, first, minus, third]
    assert [multiply(first, z) for z in roots] == roots[1:]+roots[:1]
    table = np.full(p, -1, dtype=np.int32)
    for s, z in values.items():
        table[s] = roots.index(z)
    assert np.all(table == np.where(table == -1, -1, -table[-np.arange(p)] % 4))
    return table


def channels():
    tables = {}
    for p in range(5, 257, 2):
        if p == 29 or not fmpz(p).is_prime():
            continue
        d = p-int(fmpz(-58).jacobi(p))
        if d % 4 == 0:
            tables[p] = phase_table(p, d)
            if len(tables) == CHANNELS:
                break
    assert len(tables) == CHANNELS
    return tables


def signature(u, indices, tables):
    word = np.zeros(len(indices), dtype=np.int32)
    for j, (p, table) in enumerate(tables.items()):
        scale = pow(2, u, p)
        lookup = table[(FIRST+6*np.arange(p))*scale % p]
        phase = lookup[indices % p]
        assert np.all(phase >= 0)
        word |= phase << (2*j)
    return word


def planted(words):
    return (words & 3) == ((words >> 2) & 3)


def convolve(counts):
    """Two lazy steps on every cycle via an exact separable convolution."""
    assert counts.dtype == np.int64 and counts.min() >= 0
    assert int(counts.max())*32**CHANNELS < 2**63
    for j in range(CHANNELS):
        data = counts.reshape(-1, 4, 4**j)
        out = np.empty_like(data)
        for b in range(4):
            out[:, b] = (19*data[:, b]+data[:, (b+2) % 4]
                         +6*(data[:, (b+1) % 4]+data[:, (b+3) % 4]))
        counts = out.ravel()
    return counts


def heat(words):
    counts = convolve(np.bincount(words, minlength=SPACE).astype(np.int64, copy=False))
    for query in (0, 4321, SPACE-1):
        weights = np.ones(len(words), dtype=np.int64)
        for j in range(CHANNELS):
            weights *= KERNEL[((words >> (2*j))-(query >> (2*j))) & 3]
        assert counts[query] == weights.sum()
    return counts


def train(rows, primorial, tables, rng):
    words, labels, shuffled = [], [], []
    for u in TRAIN:
        group = eligible(u, 0, rows, primorial)
        words.append(signature(u, group, tables))
        hit = truth(u, group)
        labels.append(hit)
        shuffled.append(rng.permutation(hit))
    all_words = np.concatenate(words)
    positive = np.concatenate(labels)
    print("Training total, prime, planted", len(positive), positive.sum(), planted(all_words).sum())
    models = [heat(all_words[mask]) for mask in (positive, np.concatenate(shuffled),
                                                planted(all_words))]
    return heat(all_words), models


def rank(group, words, mass, hits, rng):
    scores = [Fraction(int(hits[w]), int(mass[w])) for w in words]
    return group[sorted(rng.permutation(len(group)), key=scores.__getitem__, reverse=True)]


def freeze(split, rows, extra, primorial, tables, fitted, streams):
    name, exponents, offset = split
    mass, models = fitted
    jobs = []
    digest = sha256()
    base = denoise = extended = 0.
    for u in exponents:
        start = process_time()
        group = eligible(u, offset, rows, primorial)
        random = streams[0].permutation(group)
        ready = process_time()
        words = signature(u, group, tables)
        ranked = [rank(group, words, mass, model, stream)
                  for model, stream in zip(models, streams[1:], strict=True)]
        scored = process_time()
        deep = random[deeper_mask(u, offset, extra)[random-offset]]
        assert len(deep) >= K
        done = process_time()
        for order in (group, *ranked, random, deep):
            digest.update(np.array([u, len(order), *order], dtype="<u4").tobytes())
        jobs.append((u, group, ranked, random, deep))
        base += ready-start
        denoise += scored-ready
        extended += done-scored
    print(name, "base, ranking with controls, deeper CPU", base, denoise, extended)
    print(name, "frozen digest", digest.hexdigest(), flush=True)
    return jobs


def evaluate(name, jobs, tables, rng):
    groups = []
    control = []
    for u, group, (order, shuffled, plant), random, deep in jobs:
        groups.append((u, group, order, random, deep))
        picks = shuffled[:K]
        hits = truth(u, picks)
        assert all(bool(fmpz(candidate(u, j)).is_prime()) == b for j, b in zip(picks, hits))
        control.append((hits.sum(), planted(signature(u, plant[:K], tables)).sum(),
                        K*planted(signature(u, group, tables)).mean()))
    print(name, "shuffled-training hits, planted hits and expectation", np.sum(control, axis=0))
    report(name, groups, rng)


def main():
    ctx.threads = 1
    start = process_time()
    streams = [np.random.default_rng(s) for s in np.random.SeedSequence(SEED).spawn(11)]
    tables = channels()
    print("Phase moduli", list(tables))
    sieve = prime_table(2*LIMIT)
    rows = [row for row in forms(2*LIMIT) if sieve[row[0]] == row[0]]
    extra = [row for row in rows if row[0] > LIMIT]
    rows = [row for row in rows if row[0] <= LIMIT]
    primorial = fmpz.primorial_ui(LIMIT)
    ready = process_time()
    model = train(rows, primorial, tables, streams[0])
    fitted = process_time()
    print("Setup, fitting CPU", ready-start, fitted-ready)
    batches = [freeze(split, rows, extra, primorial, tables, model, streams[1+4*j:5+4*j])
               for j, split in enumerate(SPLITS)]
    for j, ((name, _, _), jobs) in enumerate(zip(SPLITS, batches, strict=True)):
        evaluate(name, jobs, tables, streams[9+j])
    print("Internal CPU", process_time()-start)


if __name__ == "__main__":
    main()
