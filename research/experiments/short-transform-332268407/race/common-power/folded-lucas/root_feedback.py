"""Test a binary lift with real quotient feedback and blinded sign predictions."""

import json
from math import isqrt
from pathlib import Path
import sys
from time import perf_counter, process_time

import numpy as np


STAGES = (0, 1, 2, 4, 8, 16)
SAMPLES = 8192
TRIALS = 128
CALLS = 320
BITS = 25


def is_prime(n):
    return n > 1 and all(n % q for q in range(2, isqrt(n)+1))


def signs(t, n):
    x = t % n
    return 1-2*(4*np.minimum(x, n-x) > n).astype(np.int64)


def lift(y, b):
    """Unique odd r in [0,2^b) with r² = y modulo 2^(b+2)."""
    assert 3 <= b <= 26 and np.all(y % 8 == 1)
    target = (y >> 3) & ((1 << (b-1))-1)
    w = target & 1
    inverse = np.ones_like(w)
    precision = 1
    while precision < b-1:
        precision = min(b-1, 2*precision)
        mask = (1 << precision)-1
        error = (target-w-2*w*w) & mask
        w = (w+error*inverse) & mask
        correction = (2-(1+4*w)*inverse) & mask
        inverse = (inverse*correction) & mask
    root = 1+4*w
    root = np.minimum(root, (2 << b)-root)
    assert np.all((root*root-y) % (4 << b) == 0)
    return root


def step(z, q, n):
    b = n.bit_length()
    r = lift(z+n*q, b)
    anchor = (z-1) % 8
    new_q = anchor + 8*((r*r-z-n*anchor+4*n)//(8*n))
    return r, new_q % (4 << b)


def one_step(n, z, q, r, out):
    """Check the one-step proximity and congruence from every initial state."""
    b = n.bit_length()
    power = (n+1) & -(n+1)
    after, following = step(np.full_like(q, z), out, n)
    hit = following == out
    u = after[hit]
    shift = r[hit]-u
    assert np.all(shift % 2 == 0)
    assert np.all(abs(r[hit]**2-u**2) <= 4*n)
    assert np.all(shift**2 <= 4*n)
    value = u*u//n - (r[hit]**2-u**2)
    assert np.all((-4*n <= value) & (value < 8*n))
    assert np.all((value-q[hit]) % power == 0)
    assert np.all(u[shift == 2] <= n-1)
    assert np.all(u < (1 << b))
    return int(hit.sum())


def check():
    totals = dict(lifts=0, transitions=0, stationary=0, prime_basins=0, one_step=0)
    for b in range(3, 14):
        r = np.arange(1, 1 << b, 2, dtype=np.int64)
        np.testing.assert_array_equal(lift(r*r % (4 << b), b), r)
        totals["lifts"] += len(r)
    for n in (7, 15, 23, 31, 47, 55, 103, 127, 175, 191):
        b = n.bit_length()
        R = 1 << b
        for z in range(n):
            q = np.arange((z-1) % 8, 4*R, 8, dtype=np.int64)
            r, out = step(np.full_like(q, z), q, n)
            # Generate the inverse graph by enumerating all possible odd roots.
            odds = np.arange(1, R, 2, dtype=np.int64)
            old = ((odds*odds-z)*pow(n, -1, 4*R)) % (4*R)
            order = np.argsort(old)
            np.testing.assert_array_equal(q, old[order])
            np.testing.assert_array_equal(r, odds[order])
            for u, v in zip(r.tolist(), out.tolist()):
                nearest = min((v, v-4*R, v+4*R), key=lambda a: abs(u*u-z-n*a))
                assert abs(u*u-z-n*nearest) <= 4*n
            fixed = q == out
            np.testing.assert_array_equal(fixed, r*r % n == z)
            totals["transitions"] += len(r)
            totals["stationary"] += int(fixed.sum())
            if is_prime(n):
                totals["one_step"] += one_step(n, z, q, r, out)
                basin = fixed
                assert basin.sum() <= 2
                for _ in range(6):
                    count = int(basin.sum())
                    basin = basin[out//8]
                    assert (int(basin.sum())-count)**2 <= 2*n*count
                    totals["prime_basins"] += 1
    b = 332_192_839
    assert b-2 > 316*(1 << 20) and 9 < 2**4
    # Two possible sampled roots and at most 32*k*sqrt(p) lifts per residue.
    assert 2*13+5 <= 32
    assert 1+5+31+128-(b-1)//2 == -166_096_254
    return totals


def features(z, n):
    """Given only the square and modulus, build both model inputs."""
    x = 1-2*((z[:, None] >> np.arange(BITS)) & 1)
    i, j = np.triu_indices(BITS, 1)
    cross = np.column_stack([x, x[:, i]*x[:, j]])
    q = (z-1) % 8
    terms = []
    hits = []
    for stage in range(max(STAGES)+1):
        r, next_q = step(z, q, n)
        if stage in STAGES:
            hits.append(np.count_nonzero(q == next_q))
            terms.append(signs(r, n)[:, None])
            terms.append(1-2*((r[:, None] >> np.arange(1, BITS)) & 1))
            terms.append(1-2*((next_q[:, None] >> np.arange(3, BITS+2)) & 1))
        q = next_q
    feedback = np.column_stack(terms)
    return cross, feedback, np.array(hits, dtype=np.int64)


def fit(samples):
    weights = [0, 0]
    for n, t in samples:
        for roots in np.array_split(t, 8):
            a, b, _ = features(roots*roots % n, n)
            truth = signs(roots, n)
            weights[0] += truth @ a
            weights[1] += truth @ b
    return weights


def predict(z, n, weights):
    a, b, counts = features(z, n)
    stage_size = 2*BITS-1
    assert b.shape[1] == len(STAGES)*stage_size
    answers = {"lift": b[:, 0], "iteration16": b[:, -stage_size]}
    for source, pair in weights.items():
        for key, x, w in zip(("pair", "path"), (a, b), pair):
            answers[source+"_"+key] = np.where(x @ w >= 0, 1, -1)
    return answers, counts


def nearest(n, t, labels, weights, rng):
    """Nearest Hamming template with independent uniform tie breaking."""
    centers = 5*CALLS
    odd = 2*np.arange(centers)+1
    j = np.arange(1, CALLS+1)
    template = ((odd[:, None]*j+centers)//(2*centers)) % 2
    packed = np.packbits(template, axis=1)
    rows = {}
    for block in np.array_split(labels.ravel(), 20):
        predictions, _ = predict(block, n, weights)
        for name, result in predictions.items():
            rows.setdefault(name, []).append(result)
    words = {name: np.concatenate(values).reshape(labels.shape) for name, values in rows.items()}
    # Only the controls have access to the true roots.
    truth = signs(t[:, None]*j, n)
    if is_prime(n):
        words["exact"] = truth
        words["independent65"] = truth*np.where(rng.integers(100, size=labels.shape)<65, 1, -1)
        skew = signs(5*t[:, None]*j, n)
        words["fifth"] = skew
        for j0 in (0, CALLS-1):
            root = pow(int(labels[0, j0]), (n+1)//4, n)
            assert int(signs(np.array([root]), n)[0]) == truth[0, j0]
    result = {}
    for name, word in words.items():
        winners = []
        for index, bits in enumerate(np.packbits(word < 0, axis=1)):
            distances = np.bitwise_count(packed ^ bits).sum(axis=1)
            if index == 0:
                np.testing.assert_array_equal(distances, (template != (word[0] < 0)).sum(axis=1))
            winners.append(rng.choice(np.flatnonzero(distances == distances.min())))
        error = abs(odd[winners]*n-4*centers*np.minimum(t, n-t))
        result[name] = [int(np.sum(word == truth)), int(np.sum(CALLS*error <= 2*centers*n))]
    assert "exact" not in result or result["exact"][1] == len(t)
    return result


def experiment():
    rng = np.random.default_rng(4730129)
    data = {}
    train = [(k << 18)-1 for k in (75, 83)]
    assert all(is_prime(n) and n.bit_length() == BITS for n in train)
    transfer = fit([(n, rng.integers(n, size=SAMPLES)) for n in train])
    for k, factor in ((101, 0), (107, 0), (65, 1307), (95, 1607)):
        n = (k << 18)-1
        assert n.bit_length() == BITS and is_prime(n) == (factor == 0)
        if factor:
            assert n % factor == 0 and is_prime(factor) and is_prime(n//factor)
        t = rng.integers(n, size=SAMPLES)
        roots = rng.integers(n, size=TRIALS)
        labels = (roots[:, None]**2 % n)*np.arange(1, CALLS+1)**2 % n
        # A separate within-modulus fit has no test square, even under CRT collisions.
        excluded = np.unique(np.concatenate([t*t % n, labels.ravel()]))
        pool = rng.integers(n, size=2*SAMPLES)
        pool = pool[~np.isin(pool*pool % n, excluded)][:SAMPLES]
        assert len(pool) == SAMPLES
        weights = {"other": transfer, "local": fit([(n, pool)])}
        correct = {}
        hits = np.zeros(len(STAGES), dtype=np.int64)
        for block in np.array_split(t, 8):
            predictions, counts = predict(block*block % n, n, weights)
            hits += counts
            for name, result in predictions.items():
                correct[name] = correct.get(name, 0) + int(np.sum(result == signs(block, n)))
        decoded = nearest(n, roots, labels, weights, rng)
        data[str(n)] = dict(factor=factor, correct=correct, fixed=hits.tolist(), decoded=decoded)
    return data


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("enable assertions, --record on first run only")
    start, cpu = perf_counter(), process_time()
    result = dict(checks=check(), stages=list(STAGES), samples=SAMPLES, trials=TRIALS,
                  calls=CALLS, examples=experiment())
    path = Path(__file__).with_suffix(".json")
    if sys.argv[1:]:
        with path.open("x") as out:
            json.dump(result, out, indent=2)
            out.write("\n")
    assert json.loads(path.read_bytes()) == result
    print(result["checks"])
    for modulus, row in result["examples"].items():
        print(modulus, row["correct"], row["fixed"], row["decoded"])
    print(f"{perf_counter()-start:.3f}s wall, {process_time()-cpu:.3f}s CPU")
