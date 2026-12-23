"""Predeclared held-out comparison of a diffusion classifier with a uniform sieve."""

import argparse
import os

# Set backend limits before importing either numerical package.
for setting in ("VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS",
                "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[setting] = "1"

from hashlib import sha256
from math import comb, cos, log10, pi, sin, sqrt
from time import perf_counter, process_time

import numpy as np
from flint import ctx, fmpz


SEED = 20_261_217
TRAIN = range(63, 126, 2)
HELD_OUT = range(159, 222, 2)
SIZE = 8192
LIMIT = 2**16
SIGNS = (5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
PERIODS = (3, 4, 5, 7, 11, 13)
SIGNAL = np.sqrt([0.95, 0.70, 0.35, 0.05])
NOISE = np.sqrt(1-SIGNAL**2)
TIMES = np.eye(4)
BATCH = 256
EPOCHS = 8
REPEATS = 4


def trial_primes():
    flags = bytearray([1]) * (LIMIT+1)
    for p in range(2, 257):
        if flags[p]:
            flags[p*p::p] = bytes((LIMIT-p*p)//p+1)
    primes = [p for p in range(5, LIMIT+1) if flags[p]]
    assert len(primes) == 6540
    return primes


def candidate(m, t):
    return 1 + ((6*int(t)+5) << m)


def survivors(m, primes, primorial):
    mask = bytearray([1])*SIZE
    for p in primes:
        power = pow(2, m, p)
        start = (-(1+5*power)*pow(6*power, -1, p)) % p
        if start < SIZE:
            mask[start::p] = bytes((SIZE-1-start)//p+1)
    labels = np.flatnonzero(np.frombuffer(mask, dtype=np.uint8))
    for t in [0, 1, 127, 256, SIZE-2, SIZE-1, *labels[::257]]:
        assert bool(mask[t]) == (primorial.gcd(candidate(m, t)) == 1)
    return labels


def truth(m, labels):
    """Exact for this progression by Proth's theorem and (3/N) = -1."""
    assert m % 2 and 6*SIZE < 2**m
    result = np.empty(len(labels), dtype=bool)
    for i, t in enumerate(labels):
        n = fmpz(candidate(m, t))
        assert n % 24 == 17
        result[i] = pow(fmpz(3), (n-1)//2, n) == n-1
        if i % 101 == 0:
            assert bool(n.is_prime()) == result[i]
    return result


def planted_bit(m, labels):
    """The first clean coordinate is +1 exactly when t is odd."""
    return (labels & 1) == 1


def observations(m, labels):
    bits = 2*((labels[:, None] >> np.arange(13)) & 1) - 1
    signs = []
    for p in SIGNS:
        values = np.array([pow(a, (p-1)//2, p) for a in range(p)])
        values[values == p-1] = -1
        residues = (1 + (6*labels+5)*pow(2, m, p)) % p
        signs.append(values[residues])
    clean = np.column_stack((bits, *signs)).astype(np.float64)
    assert np.all(np.abs(clean) == 1)
    phase = []
    for period in PERIODS:
        angle = 2*pi*(m % period)/period
        phase.extend((cos(angle), sin(angle)))
    return clean, np.tile(phase, (len(labels), 1))


def predict(weights, z, phase, condition, step):
    w, bias, output, offset = weights
    data = np.column_stack((z, phase, condition, TIMES[step]))
    hidden = np.tanh(data@w + bias)
    estimate = NOISE[step, None]*z + hidden@output + offset
    return estimate, hidden, data


def train(clean, phases, target, rng):
    width = clean.shape[1]
    inputs = width + phases.shape[1] + 1 + len(SIGNAL)
    weights = [rng.normal(0, 1/sqrt(inputs), (inputs, 32)), np.zeros(32),
               rng.normal(0, 0.02, (32, width)), np.zeros(width)]
    first = [np.zeros_like(w) for w in weights]
    second = [np.zeros_like(w) for w in weights]
    pools = (np.flatnonzero(~target), np.flatnonzero(target))
    iteration = 0
    losses = []
    for _ in range(EPOCHS):
        batch_losses = []
        for _ in range(0, len(clean), BATCH):
            indices = np.concatenate([rng.choice(pool, BATCH//2) for pool in pools])
            condition = 2.0*target[indices]-1
            step = rng.integers(len(SIGNAL), size=BATCH)
            epsilon = rng.standard_normal((BATCH, width))
            z = SIGNAL[step, None]*clean[indices] + NOISE[step, None]*epsilon
            estimate, hidden, data = predict(weights, z, phases[indices], condition, step)
            error = estimate-epsilon
            batch_losses.append(np.mean(error**2))
            delta = 2*error/error.size
            back = (delta@weights[2].T)*(1-hidden**2)
            gradients = (data.T@back, back.sum(axis=0), hidden.T@delta, delta.sum(axis=0))
            iteration += 1
            for w, a, b, grad in zip(weights, first, second, gradients):
                a *= 0.9
                a += 0.1*grad
                b *= 0.999
                b += 0.001*grad**2
                w -= 0.003*(a/(1-0.9**iteration))/(np.sqrt(b/(1-0.999**iteration))+1e-8)
        losses.append(float(np.mean(batch_losses)))
    return weights, losses, iteration


def diffusion_score(weights, m, labels, rng):
    clean, phase = observations(m, labels)
    errors = np.zeros((2, len(labels)))
    for t in range(len(SIGNAL)):
        step = np.full(len(labels), t)
        for _ in range(REPEATS):
            epsilon = rng.standard_normal(clean.shape)
            z = SIGNAL[t]*clean + NOISE[t]*epsilon
            for i, value in enumerate((-1.0, 1.0)):
                estimate, _, _ = predict(weights, z, phase, np.full(len(labels), value), step)
                errors[i] += np.mean((estimate-epsilon)**2, axis=1)
    errors /= len(SIGNAL)*REPEATS
    scores = errors[0]-errors[1]
    assert np.isfinite(scores).all() and len(np.unique(scores)) == len(scores)
    return scores, errors


def uniform_pmf(n, hits, k):
    """Null law for k random labels drawn without replacement at one exponent."""
    denominator = comb(n, k)
    return np.array([comb(hits, j)*comb(n-hits, k-j)/denominator for j in range(k+1)])


def summarize(ranked, rng, target_fn, description):
    distribution = np.array([1.0])
    values = []
    variance = 0.0
    denoising = 0.0
    for m, labels, scores, errors in ranked:
        target = target_fn(m, labels)
        n, hits, k = len(labels), int(target.sum()), len(labels)//10
        assert 0 < hits < n
        order = np.argsort(scores)
        chosen = order[-k:]
        observed = int(target[chosen].sum())
        expected = k*hits/n
        denoising += errors[target.astype(int), np.arange(n)].sum()
        variance += k*(hits/n)*(1-hits/n)*(n-k)/(n-1)
        distribution = np.convolve(distribution, uniform_pmf(n, hits, k))
        ranks = np.flatnonzero(target[order])+1
        auc = (int(ranks.sum())-hits*(hits+1)/2)/(hits*(n-hits))
        values.append((n, hits, k, observed, expected, auc))
    rows = np.array(values)
    n, hits, chosen, observed, expected, _ = rows.sum(axis=0)
    assert abs(distribution.sum()-1) < 1e-12
    assert abs(distribution @ np.arange(len(distribution))-expected) < 1e-8
    draws = rng.integers(len(rows), size=(20_000, len(rows)))
    lift = rows[:, 3][draws].sum(axis=1)/rows[:, 4][draws].sum(axis=1)
    auc = rows[:, 5][draws].mean(axis=1)
    print(f"Held-out eligible, {description}, selected, hits", *map(int, (n, hits, chosen, observed)))
    print("Observed, expected rates", observed/chosen, expected/chosen)
    if observed == chosen:
        # The all-success tail is a single product, far below float64 range for the control.
        log_tail = sum(log10(comb(int(h), int(k))) - log10(comb(int(n_m), int(k)))
                       for n_m, h, k, *_ in rows)
        print("Null expected, SD, log10 upper tail", expected, sqrt(variance), log_tail)
    else:
        print("Null expected, SD, upper tail", expected, sqrt(variance), distribution[int(observed):].sum())
    print("Lift, exponent 95% bootstrap", observed/expected, np.quantile(lift, (0.025, 0.975)))
    print("Mean AUC, exponent 95% bootstrap", rows[:, 5].mean(), np.quantile(auc, (0.025, 0.975)))
    print("Held-out true-class noise MSE", denoising/n)


def run(positive_control=False):
    ctx.threads = 1
    start, wall = process_time(), perf_counter()
    if positive_control:
        target_fn, description, seed = planted_bit, "odd labels", 20_261_218
    else:
        target_fn, description, seed = truth, "primes", SEED
    fit_rng, score_rng, resample_rng = map(np.random.default_rng, np.random.SeedSequence(seed).spawn(3))
    primes = trial_primes()
    primorial = fmpz.primorial_ui(LIMIT)
    inputs = []
    for m in TRAIN:
        labels = survivors(m, primes, primorial)
        inputs.append((*observations(m, labels), target_fn(m, labels)))
    clean, phases, target = [np.concatenate(group) for group in zip(*inputs)]
    del inputs
    print(f"Train eligible, {description}", len(target), int(target.sum()), flush=True)
    before = process_time()
    weights, losses, iterations = train(clean, phases, target, fit_rng)
    print("Training updates, losses, CPU", iterations, losses, process_time()-before, flush=True)
    ranked = []
    digest = sha256()
    scoring = 0.0
    for m in HELD_OUT:
        labels = survivors(m, primes, primorial)
        before = process_time()
        scores, errors = diffusion_score(weights, m, labels, score_rng)
        scoring += process_time()-before
        ranked.append((m, labels, scores, errors))
        best = labels[np.argsort(scores)[-(len(labels)//10):]]
        digest.update(np.asarray([m, len(best), *sorted(best)], dtype="<u2").tobytes())
    # Held-out targets are computed only after all rankings have been fixed.
    print("Chosen-label SHA256, scoring CPU", digest.hexdigest(), scoring, flush=True)
    summarize(ranked, resample_rng, target_fn, description)
    print("Total CPU, elapsed seconds", process_time()-start, perf_counter()-wall)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--positive-control", action="store_true",
                        help="Learn an explicitly observable low bit instead of primality.")
    run(parser.parse_args().positive_control)
