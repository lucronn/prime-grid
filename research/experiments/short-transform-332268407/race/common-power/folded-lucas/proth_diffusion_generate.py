"""Discrete absorbing diffusion on sieved Proth multiplier bits."""

from hashlib import sha256
from time import perf_counter, process_time

# Import the shared setup before NumPy so all numerical backends use one thread.
from proth_diffusion_model import (
    LIMIT, TRAIN, candidate, ctx, fmpz, np, survivors, trial_primes, truth, uniform_pmf,
)


BITS = 12
OFFSET = 1 << 20
HELD_OUT = range(401, 592, 2)
PERIODS = (5, 7, 11, 13)
PICKS = 6
SEED = 20261219


def test_survivors(m, primes, primorial):
    size = 1 << BITS
    mask = bytearray([1])*size
    for p in primes:
        start = (-candidate(m, OFFSET)*pow(6*pow(2, m, p), -1, p)) % p
        if start < size:
            mask[start::p] = bytes((size-1-start)//p+1)
    labels = OFFSET + np.flatnonzero(np.frombuffer(mask, dtype=np.uint8))
    for i in (0, 1, size-1, *range(23, size, 127)):
        assert bool(mask[i]) == (primorial.gcd(candidate(m, OFFSET+i)) == 1)
    return labels


def coordinates(labels):
    return (labels[:, None] >> np.arange(BITS)) & 1


def planted(labels):
    return ((labels >> 3) & 1) == ((labels >> 7) & 1)


def log_odds(bits):
    # Row 0 has no context. Others give one context bit fixed to 0 then 1.
    context = np.column_stack((np.ones(len(bits)), 1-bits, bits))
    ones = context.T @ bits
    zeros = context.sum(axis=0)[:, None] - ones
    return np.log((ones+32)/(zeros+32))


def fit(exponents, labels, positive):
    bits = coordinates(labels).astype(float)
    table = {}
    for period in PERIODS:
        for residue in range(period):
            group = bits[exponents % period == residue]
            target = bits[(exponents % period == residue) & positive]
            assert 0 < len(target) < len(group)
            table[period, residue] = log_odds(target) - log_odds(group)
    return table


def generate(m, labels, model, orders, rng):
    """Integrate the reverse chain exactly, and run one separate random path."""
    odds = sum(model[p, m % p] for p in PERIODS)/len(PERIODS)
    bits = coordinates(labels)
    correction = odds[1:].reshape(2, BITS, BITS) - odds[0]
    changes = correction[bits, np.arange(BITS)]
    masses = np.zeros(len(labels))
    draw = rng.integers(len(orders))
    sampled_prefix = 0
    for index, order in enumerate(orders):
        scores = np.broadcast_to(odds[0], bits.shape).copy()
        prefix = np.zeros(len(labels), dtype=int)
        mass = np.ones(len(labels))
        for j in order:
            branches = 2*prefix + bits[:, j]
            counts = np.bincount(branches, minlength=2*prefix.max()+2)
            zero = counts[2*prefix]
            one = counts[2*prefix+1]*np.exp(2*scores[:, j])
            prob_one = one/(zero+one)
            mass *= np.where(bits[:, j], one, zero)/(zero+one)
            if index == draw:
                row = np.flatnonzero(prefix == sampled_prefix)[0]
                sampled_prefix = 2*sampled_prefix + int(rng.random() < prob_one[row])
            prefix = branches
            scores += changes[:, j]
        if index == draw:
            sample, = np.flatnonzero(prefix == sampled_prefix)
        assert abs(mass.sum()-1) < 1e-11
        masses += mass
    return masses/len(orders), sample


def summarize(results, rng):
    distribution = np.array([1.0])
    rows = []
    for labels, selected, sample, target in results:
        n, hits = len(labels), int(target.sum())
        distribution = np.convolve(distribution, uniform_pmf(n, hits, PICKS))
        rows.append((n, hits, PICKS*hits/n, target[selected].sum(),
                     target[selected[0]], target[sample]))
    rows = np.array(rows)
    n, hits, expected, found, best, sampled = rows.sum(axis=0)
    assert abs(distribution.sum()-1) < 1e-10
    assert abs(distribution @ np.arange(len(distribution)) - expected) < 1e-8
    bootstrap = rng.integers(len(rows), size=(20_000, len(rows)))
    estimates = rows[:, 3][bootstrap].sum(axis=1)/rows[:, 2][bootstrap].sum(axis=1)
    print("Pool size, positive, picks, hits, expected, recall",
          int(n), int(hits), len(rows)*PICKS, int(found), expected, found/hits)
    print("Lift, bootstrap interval, upper tail",
          found/expected, np.quantile(estimates, [0.025, 0.975]), distribution[int(found):].sum())
    print("Highest mass hits, sampled hits, expected each", int(best), int(sampled), expected/PICKS)


def run():
    ctx.threads = 1
    start, wall = process_time(), perf_counter()
    order_rng, prime_rng, control_rng, boot_rng = map(
        np.random.default_rng, np.random.SeedSequence(SEED).spawn(4))
    orders = [order_rng.permutation(BITS) for _ in range(8)]
    primes = trial_primes()
    primorial = fmpz.primorial_ui(LIMIT)
    exponents, training, positives = [], [], []
    for m in TRAIN:
        labels = survivors(m, primes, primorial)
        exponents.append(np.full(len(labels), m))
        training.append(labels)
        positives.append(truth(m, labels))
    exponents = np.concatenate(exponents)
    training = np.concatenate(training)
    positives = np.concatenate(positives)
    print("Training survivors, primes, CPU", len(training), positives.sum(), process_time()-start)
    before = process_time()
    model = fit(exponents, training, positives)
    print("Fit CPU", process_time()-before)
    control = fit(exponents, training, planted(training))

    # Freeze all proposals, including random paths, before testing any new row.
    validation = []
    digest = sha256()
    sieve_time = generation_time = 0
    for m in HELD_OUT:
        before = process_time()
        labels = test_survivors(m, primes, primorial)
        sieve_time += process_time() - before
        before = process_time()
        masses, sample = generate(m, labels, model, orders, prime_rng)
        selected = np.argsort(-masses, kind="stable")[:PICKS]
        generation_time += process_time() - before
        if m == HELD_OUT.start:
            flat = {key: np.zeros_like(value) for key, value in model.items()}
            uniform, _ = generate(m, labels, flat, orders, np.random.default_rng(0))
            assert np.max(np.abs(uniform-1/len(labels))) < 1e-14
        digest.update(np.asarray([m, *labels[selected], labels[sample]], dtype="<u4").tobytes())
        planted_mass, planted_sample = generate(m, labels, control, orders, control_rng)
        planted_selected = np.argsort(-planted_mass, kind="stable")[:PICKS]
        validation.append((m, labels, selected, sample, planted_selected, planted_sample))
    print("Sieve, guided generation CPU", sieve_time, generation_time)
    print("Proposal digest", digest.hexdigest(), flush=True)

    prime_results, control_results = [], []
    before = process_time()
    for m, labels, selected, sample, planted_selected, planted_sample in validation:
        target = truth(m, labels)
        prime_results.append((labels, selected, sample, target))
        control_results.append((labels, planted_selected, planted_sample, planted(labels)))
    print("Validation labels CPU", process_time()-before)
    before = process_time()
    for m, (labels, selected, sample, target) in zip(HELD_OUT, prime_results):
        for index in {*selected, sample}:
            n = fmpz(candidate(m, labels[index]))
            assert bool(n.is_prime()) == bool(target[index])
    print("Independent checks on all selected and sampled CPU", process_time()-before)
    print("Primality")
    summarize(prime_results, boot_rng)
    print("Planted agreement")
    summarize(control_results, boot_rng)
    print("Total CPU, elapsed", process_time()-start, perf_counter()-wall)


if __name__ == "__main__":
    run()

