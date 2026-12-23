"""Frozen replication of expected first-draw prime yield on two new blocks."""

from hashlib import sha256
from time import process_time

from proth_diffusion_fareyorders import (
    BITS, LIMIT, PERIODS, all_orders, ctx, eligible, fmpz, forms, graph,
    np, prime_table, training, truth,
)

SPLITS = (
    ("Reserve", range(272, 288), (1 << 23)+(1 << 20)+(1 << 16)),
    ("Second", range(320, 336), (1 << 25)+(1 << 24)+(1 << 23)+(1 << 20)),
)
RANDOMIZATIONS = 4095
SEED = 2_026_121_727


def freeze(split, rows, primorial, model, edges):
    name, exponents, offset = split
    digest = sha256()
    batch = []
    for u in exponents:
        group = eligible(u, offset, rows, primorial)
        odds = sum(model[p, (2*u+1) % p] for p in PERIODS)/len(PERIODS)
        mass, margin = all_orders(group, odds, edges)
        assert margin > 1e-12
        digest.update(np.asarray([u, len(group), *group], dtype="<u4").tobytes())
        digest.update(mass.astype("<f8").tobytes())
        batch.append((u, group, mass))
    print(name, "SHA-256", digest.hexdigest(), flush=True)
    return batch


def evaluate(name, batch, permute, boot):
    start = process_time()
    data = []
    null = np.zeros(RANDOMIZATIONS)
    total = hits = 0
    testing = 0.
    for u, group, mass in batch:
        before = process_time()
        positive = truth(u, group)
        testing += process_time()-before
        n, h = len(group), int(positive.sum())
        total += n
        hits += h
        data.append((mass[positive].sum(), h/n))
        for j in range(len(null)):
            null[j] += mass[permute.choice(n, h, replace=False)].sum()
    values = np.asarray(data)
    observed, expected = values.sum(axis=0)
    extreme = int((null >= observed).sum())
    p = (1+extreme)/(RANDOMIZATIONS+1)
    resampled = values[boot.integers(len(batch), size=(20_000, len(batch)))].sum(axis=1)
    interval = np.quantile(resampled[:, 0]/resampled[:, 1], [0.025, 0.975])
    print(name, "survivors, primes", total, hits)
    print("Expected primes, uniform, lift, bootstrap", observed, expected,
          observed/expected, interval)
    print("Extreme permutations, plus-one p, random central range", extreme, p,
          np.quantile(null, [0.025, 0.975]))
    print("Test CPU, evaluation CPU", testing, process_time()-start, flush=True)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    table = prime_table(LIMIT)
    rows = [row for row in forms(LIMIT) if table[row[0]] == row[0]]
    primorial = fmpz.primorial_ui(LIMIT)
    model, _ = training(rows, primorial)
    edges = graph(BITS)
    streams = [np.random.default_rng(s) for s in np.random.SeedSequence(SEED).spawn(4)]
    batches = [freeze(split, rows, primorial, model, edges) for split in SPLITS]
    print("Training, sieve, all predictions CPU", process_time()-start, flush=True)
    for j, batch in enumerate(batches):
        evaluate(SPLITS[j][0], batch, streams[2*j], streams[2*j+1])
    print("Internal CPU", process_time()-start)
