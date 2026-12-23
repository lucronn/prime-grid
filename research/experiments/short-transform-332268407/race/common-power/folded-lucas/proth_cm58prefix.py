"""Rank sieved Proth candidates by a masked diffusion model of early squarings."""

from hashlib import sha256
from time import process_time

from proth_diffusion_fareyboxneural import WIDTH, fit, planted, score
from proth_diffusion_fareyheat import (
    FIRST, K, LIMIT, candidate, ctx, deeper_mask, eligible, fmpz, forms, np,
    prime_table, report, truth,
)

TRAIN = range(48, 64), 8_730_319
SPLITS = (
    ("Test", range(112, 136), 23_900_831),
    ("Replication", range(196, 220), 55_080_749),
)
SEED = 2_026_121_797


def features(u, group):
    """Bits observable before any late squarings or primality labels."""
    assert WIDTH == 24
    data = np.empty((len(group), WIDTH), dtype=float)
    for row, i in enumerate(group):
        k = 29*(FIRST+6*int(i))**2
        n = fmpz(candidate(u, i))
        x = pow(fmpz(3), k, n)
        for j in range(WIDTH//2):
            if j:
                x = x*x % n
            data[row, 2*j] = 1 if x % 2 else -1
            data[row, 2*j+1] = 1 if 2*x > n else -1
            if row % 257 == 0:
                assert x == pow(3, k << j, int(n))
    return data


def train(rows, primorial, paths, streams):
    exponents, offset = TRAIN
    inputs, outcomes, shuffled = [], [], []
    for u in exponents:
        group = eligible(u, offset, rows, primorial)
        inputs.append(features(u, group))
        actual = truth(u, group)
        outcomes.append(actual)
        shuffled.append(streams[0].permutation(actual))
    data = np.vstack(inputs)
    targets = np.concatenate(outcomes), np.concatenate(shuffled), planted(data)
    print("Training count, prime count, planted count", len(data), targets[0].sum(), targets[2].sum())
    return [fit(data, y, paths, rng) for y, rng in zip(targets, streams[1:], strict=True)]


def freeze(split, rows, extra, primorial, paths, models, rng):
    name, exponents, offset = split
    digest = sha256()
    groups = []
    times = np.zeros(3)
    planted_hits = planted_expected = 0
    for u in exponents:
        group = eligible(u, offset, rows, primorial)
        start = process_time()
        data = features(u, group)
        ready = process_time()
        orders = []
        for model in models:
            log_odds = score(model, data, paths)
            assert np.isfinite(log_odds).all()
            orders.append(group[np.argsort(-log_odds, kind="stable")])
        ranked = process_time()
        random = rng.permutation(group)
        deeper = random[deeper_mask(u, offset, extra)[random-offset]]
        times += (ready-start, ranked-ready, process_time()-ranked)
        assert len(deeper) >= K
        for order in (group, *orders, random, deeper):
            digest.update(np.asarray([u, len(order), *order], dtype="<u4").tobytes())
        positive = planted(data)
        planted_hits += positive[np.searchsorted(group, orders[2][:K])].sum()
        planted_expected += K*positive.mean()
        groups.append((u, group, *orders[:2], random, deeper))
    print(name, "prefix, three scorers, extending sieve CPU", times)
    print("Planted hits and expectation", planted_hits, planted_expected)
    print("Ranking SHA-256", digest.hexdigest(), flush=True)
    return groups


def evaluate(name, groups, rng):
    primary = []
    shuffled_hits = 0
    for u, group, order, shuffled, random, deeper in groups:
        primary.append((u, group, order, random, deeper))
        outcomes = truth(u, shuffled[:K])
        shuffled_hits += outcomes.sum()
        for i, hit in zip(shuffled[:K], outcomes, strict=True):
            assert bool(fmpz(candidate(u, i)).is_prime()) == hit
    print("Shuffled training hits", shuffled_hits)
    report(name, primary, rng)


def main():
    ctx.threads = 1
    start = process_time()
    streams = [np.random.default_rng(s) for s in np.random.SeedSequence(SEED).spawn(9)]
    paths = np.stack([streams[0].permutation(WIDTH).reshape(6, 4) for _ in range(4)])
    table = prime_table(2*LIMIT)
    sieve = [row for row in forms(2*LIMIT) if table[row[0]] == row[0]]
    rows = [row for row in sieve if row[0] <= LIMIT]
    extra = [row for row in sieve if row[0] > LIMIT]
    primorial = fmpz.primorial_ui(LIMIT)
    models = train(rows, primorial, paths, streams[1:5])
    print("Setup and training CPU", process_time()-start, flush=True)
    batches = [freeze(split, rows, extra, primorial, paths, models, streams[5+i])
               for i, split in enumerate(SPLITS)]
    for i, batch in enumerate(batches):
        evaluate(SPLITS[i][0], batch, streams[7+i])
    print("Internal CPU seconds", process_time()-start)


if __name__ == "__main__":
    main()
