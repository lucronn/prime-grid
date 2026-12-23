"""Six-step neural masked diffusion on the two sides of twelve mirror comparisons."""

from hashlib import sha256
from time import process_time

from proth_cm58wrapcenter import FIRST, U, centered
from proth_cm58wrapsigns import (
    K, LIMIT, deeper_mask, eligible, evaluate, forms, prime_table, report, truth,
)
from proth_diffusion_fareyboxneural import WIDTH, ctx, fit, fmpz, np, planted, score

TRAIN = range(83, 99), 15_228_913
TESTS = (("Test", range(163, 179), 38_903_113),
         ("Replication", range(259, 275), 57_289_621))
SEED = 2_026_121_977
LAGS = range(7, 19)


def word(s):
    packed = 0
    for k, j in enumerate(LAGS):
        modulus = 3**(j+1)
        x, y = 58*s % modulus, s % modulus
        forward = centered(x, y, j)
        reverse = centered(y, x, j)
        pair = int(forward > reverse) + 2*((forward-reverse) % 2)
        packed |= pair << (2*k)
    return packed


def features(u, group):
    period = 3**(LAGS.stop)
    values = (FIRST+6*group)*pow(2, u, period) % period
    words = np.fromiter(map(word, values.tolist()), dtype=np.uint32, count=len(group))
    for row in range(0, len(group), 251):
        s = (FIRST+6*int(group[row])) << u
        exact = []
        for j in LAGS:
            forward = centered(58*s, s, j)
            reverse = centered(58*s, s, -j)
            exact.extend([int(forward > reverse), (forward-reverse) % 2])
        assert words[row] == sum(v << k for k, v in enumerate(exact))
    return 2.*((words[:, None] >> np.arange(WIDTH)) & 1)-1.


def train(rows, primorial, paths, streams):
    inputs, labels, shuffled = [], [], []
    for u in TRAIN[0]:
        group = eligible(u, TRAIN[1], rows, primorial)
        inputs.append(features(u, group))
        labels.append(truth(u, group))
        shuffled.append(streams[1].permutation(labels[-1]))
    x = np.vstack(inputs)
    y = np.concatenate(labels)
    targets = y, np.concatenate(shuffled), planted(x)
    print("Training total, primes, planted", len(y), y.sum(), targets[2].sum(), flush=True)
    return [fit(x, target, paths, rng) for target, rng in zip(targets, streams[2:5], strict=True)]


def freeze(split, models, paths, rows, extra, primorial, rng):
    name, exponents, offset = split
    groups = []
    digest = sha256()
    for u in exponents:
        group = eligible(u, offset, rows, primorial)
        x = features(u, group)
        selections = []
        for model in models:
            scores = score(model, x, paths)
            assert np.isfinite(scores).all()
            selections.append(group[np.argsort(-scores, kind="stable")[:K]])
        primary, shuffled, plant = selections
        random = rng.permutation(group)
        deeper = random[deeper_mask(u, offset, extra)[random-offset]]
        picks = np.stack((primary, shuffled, random[:K], deeper[:K]))
        control = planted(x)[np.searchsorted(group, plant)].sum()
        digest.update(np.vstack((picks, plant)).astype("<u4").tobytes())
        groups.append((u, group, picks, deeper, control))
    print(name, "picks SHA-256", digest.hexdigest(), flush=True)
    return groups


def main():
    ctx.threads = 1
    start = process_time()
    assert WIDTH == 2*len(LAGS) and K == 12 and LIMIT == 131_072
    assert 2**26*7*3**LAGS.stop < 2**63
    streams = [np.random.default_rng(s) for s in np.random.SeedSequence(SEED).spawn(7)]
    paths = np.stack([streams[0].permutation(WIDTH).reshape(6, 4) for _ in range(4)])
    table = prime_table(2*LIMIT)
    sieve = [row for row in forms(2*LIMIT) if table[row[0]] == row[0]]
    rows = [row for row in sieve if row[0] <= LIMIT]
    extra = [row for row in sieve if row[0] > LIMIT]
    primorial = fmpz.primorial_ui(LIMIT)
    models = train(rows, primorial, paths, streams)
    print("Through fit CPU", process_time()-start, flush=True)
    batches = [freeze(split, models, paths, rows, extra, primorial, streams[5+i])
               for i, split in enumerate(TESTS)]
    print("Through rankings CPU", process_time()-start, flush=True)
    total = np.ones(1)
    hits = 0
    for (name, _, _), groups in zip(TESTS, batches, strict=True):
        pmf, count = evaluate(name, groups)
        total = np.convolve(total, pmf)
        hits += count
    report("Combined", total, hits)
    period = 3**LAGS.stop
    full = np.arange(4096, dtype=np.int64)
    residues = (FIRST+6*full)*pow(2, U, period) % period
    x = np.asarray([word(s) for s in residues.tolist()], dtype=np.uint32)
    logits = score(models[0], 2.*((x[:, None] >> np.arange(WIDTH)) & 1)-1., paths)
    assert np.isfinite(logits).all()
    print("Full-size raw sample, unique words, log-ratio range", len(x), len(set(x)),
          logits.min(), logits.max())
    print("Total CPU", process_time()-start)


if __name__ == "__main__":
    main()
