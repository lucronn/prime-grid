"""Exact binary diffusion ranking on fresh groups and a noisy-sampler bound."""

from fractions import Fraction
from hashlib import sha256
from time import process_time

# Import this first so numerical packages inherit the one-thread limits.
from proth_diffusion_model import (
    LIMIT, PERIODS, SIZE, TRAIN, ctx, fmpz, np, planted_bit, survivors,
    trial_primes, truth, uniform_pmf,
)
from proth_diffusion_walk import walk_mask


FRESH = range(239, 302, 2)
REPLICATION = range(319, 382, 2)
LOW_BITS = 19
HIGH_BITS = 26 - LOW_BITS


def diffuse(counts, bits):
    """Apply the unnormalized one-quarter flip kernel on each row exactly."""
    data = counts.astype(np.int64)
    for bit in range(bits):
        blocks = data.reshape(-1, 2, 1 << bit)
        left, right = blocks[:, 0], blocks[:, 1]
        total = left + right
        blocks *= 2
        left += total
        right += total
    return data


def training(primes, primorial):
    counts = np.zeros((3, len(TRAIN), SIZE), dtype=np.uint8)
    for i, m in enumerate(TRAIN):
        labels = survivors(m, primes, primorial)
        counts[0, i, labels] = 1
        counts[1, i, labels] = truth(m, labels)
        counts[2, i, labels] = planted_bit(m, labels)
    print("Training rows, prime and planted counts", counts.sum(axis=(1, 2)))
    model = diffuse(counts, 13)
    assert np.array_equal(model.sum(axis=2), counts.sum(axis=2) * 4**13)
    for i, x in ((0, 0), (15, 3141), (31, 8191)):
        weights = np.array([3**(13 - (x ^ t).bit_count()) for t in range(SIZE)])
        assert np.array_equal(model[:, i, x], counts[:, i] @ weights)
    return model


def rank(model, m, labels):
    """Order both targets by exact posterior probability, then ascending label."""
    weights = [1 << sum((m - source) % p == 0 for p in PERIODS) for source in TRAIN]
    totals, primes, planted = (
        model[:, :, labels] * np.array(weights)[None, :, None]
    ).sum(axis=1)
    result = []
    for hits in (primes, planted):
        scores = [Fraction(int(h), int(n)) for h, n in zip(hits, totals)]
        order = sorted(range(len(labels)), key=scores.__getitem__, reverse=True)
        result.append(labels[order])
    return result


def evaluate(ranked, target, name):
    """Evaluate the prespecified top percent, top single pick and within-group AUC."""
    n = hits = 0
    auc = []
    observed = [0, 0]
    expected = [0.0, 0.0]
    null = [np.ones(1), np.ones(1)]
    for m, labels in ranked:
        positive = target(m, labels)
        size, count = len(labels), int(positive.sum())
        n += size
        hits += count
        assert 0 < count < size
        ranks = np.flatnonzero(positive)
        inversions = int(ranks.sum()) - count * (count - 1) // 2
        auc.append(1 - inversions / (count * (size - count)))
        for i, k in enumerate((size // 100, 1)):
            observed[i] += int(positive[:k].sum())
            expected[i] += k * count / size
            null[i] = np.convolve(null[i], uniform_pmf(size, count, k))
    print(name, "eligible, positives and mean AUC", n, hits, np.mean(auc))
    for desc, actual, mean, pmf in zip(("Top percent", "Top one"), observed, expected, null):
        assert abs(pmf.sum() - 1) < 1e-12
        assert abs(pmf @ np.arange(len(pmf)) - mean) < 1e-9
        print(desc, "picks, hits, expected, lift and upper tail",
              len(pmf) - 1, actual, mean, actual / mean, pmf[actual:].sum())


def experiment(exponents, model, primes, primorial):
    ranked = [[], []]
    digests = [sha256(), sha256()]
    for m in exponents:
        labels = survivors(m, primes, primorial)
        for i, order in enumerate(rank(model, m, labels)):
            ranked[i].append((m, order))
            digests[i].update(np.asarray([m, len(order), *order], dtype="<u2").tobytes())
    print("Exponents and full rankings SHA-256", exponents[0], exponents[-1],
          *(d.hexdigest() for d in digests), flush=True)
    evaluate(ranked[0], truth, "Primes")
    evaluate(ranked[1], planted_bit, "Planted low bit")


def archive_bound():
    """Bound the largest probability after a noisy final proposal and rejection."""
    archive = np.frombuffer(walk_mask(), dtype=np.uint8).reshape(1 << HIGH_BITS, -1)
    counts = np.zeros((1 + HIGH_BITS, 1 << LOW_BITS), dtype=np.uint8)
    for high, chunk in enumerate(archive):
        row = np.unpackbits(chunk, bitorder="little")
        counts[0] += row
        for j in range(HIGH_BITS):
            if high >> j & 1:
                counts[1 + j] += row
    size = int(counts[0].sum())
    assert size == 4_798_646
    mass = diffuse(counts[0], LOW_BITS)
    assert int(mass.sum()) == size * 4**LOW_BITS
    max_distance = np.zeros_like(mass)
    for count in counts[1:]:
        ones = diffuse(count, LOW_BITS)
        max_distance += np.maximum(ones, mass - ones)
    assert all(3**(7 - d) >= 243 - 54 * d for d in range(8))
    lower = 243 * mass - 54 * max_distance
    minimum = int(lower.min())
    assert minimum == 131_497_897_563_180
    assert size * 3**26 < 92_759 * minimum
    # Recheck the minimizing center by direct Hamming weights.
    center = int(lower.argmin())
    distances = np.bitwise_count(np.arange(1 << LOW_BITS, dtype=np.uint32) ^ center)
    weights = np.array([3**(LOW_BITS - j) for j in range(LOW_BITS + 1)])[distances]
    total, *ones = counts @ weights
    assert 243 * total - 54 * sum(max(k, total - k) for k in ones) == minimum
    print("Minimum, minimizing low index, maximum lift bound",
          minimum, center, size * 3**26 / minimum)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    primes = trial_primes()
    primorial = fmpz.primorial_ui(LIMIT)
    model = training(primes, primorial)
    experiment(FRESH, model, primes, primorial)
    experiment(REPLICATION, model, primes, primorial)
    print("Experiment CPU seconds", round(process_time() - start, 4), flush=True)
    archive_bound()
    print("Total CPU seconds", round(process_time() - start, 4))
