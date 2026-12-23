"""Held-out sequential generation using eightfold odds guidance at each reveal."""

from hashlib import sha256
from time import process_time

from proth_diffusion_fareylearn import (
    LIMIT, TRAIN, ctx, eligible, fmpz, forms, np, prime_table, truth,
)
from proth_diffusion_fareyheat import K, deeper_mask, report
from proth_diffusion_generate import BITS, PERIODS, coordinates, fit, planted


SEED = 2_026_121_726
SPLITS = (
    ("First", range(184, 200), (1 << 24)+(1 << 20)+(1 << 17)),
    ("Replication", range(240, 256), (1 << 25)+(1 << 21)+(1 << 18)),
)


def training(rows, primorial):
    groups = [eligible(u, 0, rows, primorial) for u in TRAIN]
    exponents = np.concatenate([np.full(len(group), 2*u+1) for u, group in zip(TRAIN, groups)])
    indices = np.concatenate(groups)
    positive = np.concatenate([truth(u, group) for u, group in zip(TRAIN, groups)])
    print("Training size, primes", len(indices), positive.sum())
    return fit(exponents, indices, positive), fit(exponents, indices, planted(indices))


def reveal(u, group, model, rng):
    """Reverse the masking chain with integer weights and no repeat proposals."""
    odds = sum(model[p, (2*u+1) % p] for p in PERIODS)/len(PERIODS)
    changes = odds[1:].reshape(2, BITS, BITS)-odds[0]
    bits = coordinates(group)
    available = np.ones(len(group), dtype=bool)
    chosen = []
    margin = float("inf")
    for _ in range(K):
        remaining = np.flatnonzero(available)
        scores = odds[0].copy()
        for j in rng.permutation(BITS):
            values = bits[remaining, j]
            ones = int(values.sum())
            zeros = len(values)-ones
            if ones and zeros:
                margin = min(margin, abs(scores[j]))
            if scores[j] > 0:
                ones *= 8
            elif scores[j] < 0:
                zeros *= 8
            bit = int(rng.integers(ones+zeros) < ones)
            remaining = remaining[values == bit]
            scores += changes[bit, j]
        i, = remaining
        available[i] = False
        chosen.append(group[i])
    assert len(set(chosen)) == K
    return np.array(chosen), margin


def freeze(split, models, rows, more, primorial, streams):
    name, exponents, offset = split
    digest = sha256()
    batches = []
    control = []
    base = sampling = deeper = 0
    minimum = float("inf")
    for u in exponents:
        start = process_time()
        group = eligible(u, offset, rows, primorial)
        random = streams[2].permutation(group)
        ready = process_time()
        draws, gap = reveal(u, group, models[0], streams[0])
        sampled = process_time()
        deep = random[deeper_mask(u, offset, more)[random-offset]]
        done = process_time()
        plant, planted_gap = reveal(u, group, models[1], streams[1])
        minimum = min(minimum, gap, planted_gap)
        assert len(deep) >= K
        control.append((int(planted(plant).sum()), K*planted(group).mean()))
        for labels in (group, draws, random, deep, plant):
            digest.update(np.array([u, len(labels), *labels], dtype="<u4").tobytes())
        batches.append((u, group, draws, random, deep))
        base += ready-start
        sampling += sampled-ready
        deeper += done-sampled
    print(name, "planted hits and expectation", np.sum(control, axis=0))
    print("Smallest absolute correction on a genuine choice", minimum)
    print("Base, proposals, extra sieve CPU", base, sampling, deeper)
    print("Frozen SHA-256", digest.hexdigest(), flush=True)
    return batches


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    table = prime_table(2*LIMIT)
    primes = [row for row in forms(2*LIMIT) if table[row[0]] == row[0]]
    rows = [row for row in primes if row[0] <= LIMIT]
    more = [row for row in primes if row[0] > LIMIT]
    primorial = fmpz.primorial_ui(LIMIT)
    ready = process_time()
    models = training(rows, primorial)
    print("Setup and training CPU", ready-start, process_time()-ready)
    streams = [np.random.default_rng(s) for s in np.random.SeedSequence(SEED).spawn(5)]
    frozen = [freeze(split, models, rows, more, primorial, streams) for split in SPLITS]
    for (name, _, _), groups, rng in zip(SPLITS, frozen, streams[3:], strict=True):
        report(name, groups, rng)
    print("Internal CPU", process_time()-start)
