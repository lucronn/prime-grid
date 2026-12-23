"""Test a fitted interaction score on an unseen extension of Prime Grid's diagonal."""

from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_census_diagonal import BLOCK, GAP, SPAN, STEP, WIDTH, holdout, predict_shift
from grid_full_parity import mask_budget, upper
from grid_strip_holdout import Score, small_primes

SOURCE = 31_880
LENGTH = 16_384
TRAIN_START = 196_609
TEST_START = TRAIN_START + LENGTH
BASE = tuple(p for p in small_primes(719) if p != 2)
EXTRA = tuple(p for p in small_primes(2_657) if p > 719)


def strike(start, inverses):
    keep = np.ones(LENGTH, dtype=bool)
    for p, inverse in inverses:
        keep[(-start * inverse) % p::p] = False
    return keep


def panel(first):
    """Both grid halves, increasing row index away from the center."""
    inverses = [(p, pow(STEP, -1, p)) for p in BASE]
    lines = []
    residues = set()
    for line in range(SOURCE, SOURCE + SPAN):
        z = line - (WIDTH - 1)
        for sign in (-1, 1):
            a = 1 + first * STEP + sign * z
            b = a + sign * GAP
            residues.update((a % STEP, b % STEP))
            if a % 2:
                keep = strike(a, inverses) & strike(b, inverses)
                lines.append((a, b, np.flatnonzero(keep)))
    assert len(residues) == 4 * SPAN and len(lines) == SPAN
    targets = np.concatenate([b + indices * STEP for _, b, indices in lines])
    sources = np.concatenate([a + indices * STEP for a, _, indices in lines])
    blocks = np.concatenate([i * (LENGTH // BLOCK) + indices // BLOCK
                             for i, (_, _, indices) in enumerate(lines)])
    return lines, targets, sources, blocks


def labels(numbers):
    return np.fromiter((fmpz(int(n)).is_prime() for n in numbers), bool, len(numbers))


def bit_features(numbers):
    """All 33 bits. The constant bottom and top bits also supply intercepts."""
    assert (numbers % 2 == 1).all() and 2**32 <= numbers.min() <= numbers.max() < 2**33
    bits = np.arange(33)
    values = ((numbers[:, None] >> bits) & 1).astype(np.int8) * 2 - 1
    return values[:, :16], values[:, 16:]


def fit(numbers, prime):
    low, high = bit_features(numbers)
    # Sign of the exact covariance numerator. Ties have weight +1.
    centered = len(prime) * prime.astype(np.int64) - int(prime.sum())
    covariance = low.T @ (centered[:, None] * high)
    return np.where(covariance < 0, -1, 1).astype(np.int16)


def predict(numbers, weights):
    low, high = bit_features(numbers)
    return ((low @ weights) * high).sum(axis=1)


def residue_matches(numbers):
    """Inner product of concatenated one-hot encodings, without materializing zeros."""
    low = numbers % 65_536
    high = numbers // 65_536
    count = np.zeros(len(numbers), dtype=np.int16)
    for p in EXTRA:
        count += low % p == ((-65_536) % p * high) % p
    return count


def pair_stats(blocks, source, target):
    def per_block(mask):
        return np.bincount(blocks[mask], minlength=SPAN * (LENGTH // BLOCK))

    score = Score()
    score.add(per_block(np.ones(len(target), dtype=bool)), per_block(source),
              per_block(target), per_block(source & target))
    score.report("Fresh pairs after joint screen")
    return score


def top_half(order, prime):
    selected = order[:len(order) // 2]
    s = Score()
    s.add(np.array([len(prime)]), np.array([len(selected)]),
          np.array([prime.sum()]), np.array([prime[selected].sum()]))
    s.report("Fitted top half")
    return s


def replay():
    assert predict_shift(SOURCE) == GAP and len(EXTRA) == 256
    start = process_time()
    _, training, _, _ = panel(TRAIN_START)
    train_labels = labels(training)
    assert (len(training), train_labels.sum()) == (166_080, 86_835)
    weights = fit(training, train_labels)
    print("Training CPU seconds including panel and training labels", process_time() - start)

    lines, test, sources, groups = panel(TEST_START)
    assert training.max() < min(test.min(), sources.min())
    start = process_time()
    scores = predict(test, weights)
    ties = np.random.default_rng(2310).permutation(len(test))
    order = np.lexsort((ties, -scores))
    print("Scoring and sorting CPU seconds", process_time() - start)
    start = process_time()
    matches = residue_matches(test)
    print("Residue overlap CPU seconds", process_time() - start)
    start = process_time()
    inverses = [(p, pow(STEP, -1, p)) for p in EXTRA]
    deeper = np.concatenate([strike(b, inverses)[indices] for _, b, indices in lines])
    print("Direct progression screen CPU seconds", process_time() - start)
    assert np.array_equal(deeper, matches == 0)

    actual = labels(test)
    source_prime = labels(sources)
    assert deeper[actual].all()
    print("Survivors, positive labels, after deeper sieve, yield ratio",
          len(test), actual.sum(), deeper.sum(), len(test) / deeper.sum())
    new = pair_stats(groups, source_prime, actual)
    fitted = top_half(order, actual)
    deeper_order = np.lexsort((ties[deeper], -scores[deeper]))
    second = top_half(deeper_order, actual[deeper])
    assert (new.eligible, new.picks, new.positives, new.hits) == (165_440, 85_861, 85_942, 44_648)
    assert (fitted.hits, second.hits, second.eligible) == (42_899, 42_897, 139_931)

    # Original reverse-order progression sieve, independent of the FLINT calls.
    _, backup = holdout(SOURCE, TEST_START, TEST_START + LENGTH - 1)
    assert (new.eligible, new.picks, new.positives, new.hits) == (
        backup.eligible, backup.picks, backup.positives, backup.hits)
    assert abs(new.expected - backup.expected) < 1e-7
    assert abs(new.variance - backup.variance) < 1e-7


def limits():
    """Evaluate the selector bounds with outward-rounded ball arithmetic."""
    log2 = arb(2).log()
    for bits, products, intervals, reciprocal_gap in (
        (28, 900_000, 262_143, 5_000),
        (50, 440_000, 131_071, 2_400),
    ):
        budget = mask_budget(bits)
        fixed = upper(budget, 272 // 2, 14)
        binary = upper(budget, products // 2, 14)

        log_mass = intervals + arb(24 * intervals**2).log()
        grid_cost = int((log_mass / log2).ceil().unique_fmpz())
        exact = upper(budget, grid_cost, 14)

        # Product of a squared Chebyshev window and a normalized Fejer kernel.
        degree = 68 * reciprocal_gap
        width = 2 * reciprocal_gap
        total = degree + width - 1
        tail = 4 * arb(2 * total + 1) / width * arb(-34).exp()
        log_mass = arb(2 * (total + 1)).log() + total * (1 + arb(2).sqrt()).log()
        smooth_cost = int((log_mass / log2).ceil().unique_fmpz())
        smooth = upper(budget, smooth_cost, 14 + tail * 2**28) / (1 - tail)
        assert tail < arb("4.8e-13") and fixed < arb("0.000489")
        assert all(bound < arb("0.5") for bound in (binary, exact, smooth))
        print("Screen bits, interpolation cost, smoothing cost", bits, grid_cost, smooth_cost)
        print("Probability ceilings for 272 products, many products, grid and real score",
              *(v.str(12) for v in (fixed, binary, exact, smooth)))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for this replay")
    ctx.prec = 160
    ctx.threads = 1
    replay()
    limits()
