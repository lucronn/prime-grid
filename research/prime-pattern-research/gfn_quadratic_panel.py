"""Replay the two shifted-quadratic GFN panels and the interpolation bounds."""

from dataclasses import dataclass
from hashlib import sha256
from math import factorial, log1p
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz
from gmpy2 import iroot, is_power, powmod


@dataclass
class Panel:
    j: int
    shift: int
    values: np.ndarray
    early: np.ndarray
    primary: np.ndarray
    deep: np.ndarray
    choices: np.ndarray
    rng: np.random.Generator


def local_scores(length, shift, offsets, primes):
    """Count t modulo q across whole periods, independent of the panel rows."""
    scores = np.zeros(len(offsets))
    checks = 0
    for k, q in primes:
        if not 32 <= k < 256:
            continue
        roots = [z for z in range(q) if pow(z, length, q) == q - 1]
        assert len(roots) == length
        squares = {x * x % q for x in range(1, q)}
        inverse = pow(2, -shift, q)
        for col, offset in enumerate(offsets):
            residues = [(z * inverse - offset) % q for z in roots]
            count = sum(r == 0 for r in residues) + 2 * sum(r in squares for r in residues)
            if col in (0, len(offsets) - 1):
                assert count == sum(
                    pow((x * x + offset) << shift, length, q) == q - 1
                    for x in range(q)
                )
                checks += 1
            scores[col] += log1p((length - count) / (q - length))
    print("full-period checks", checks, "score range", scores.min(), scores.max())
    return scores


def select(pool, quotas, ties, scores):
    choice = np.zeros_like(pool)
    for row, mask in enumerate(pool):
        columns = np.flatnonzero(mask)
        assert len(columns) >= quotas[row]
        order = np.lexsort((ties[row, columns], -scores[columns]))
        choice[row, columns[order[:quotas[row]]]] = True
    return choice


def freeze(j, shift, first_t, first_offset, expected_hash):
    start = process_time()
    length = 1 << j
    ts = range(first_t, first_t + 192, 2)
    offsets = range(first_offset, first_offset + 128, 2)
    values = np.array([[t * t + c for c in offsets] for t in ts], dtype=np.int64)
    assert values.max() < 1 << shift and np.unique(values).size == values.size
    eligible = np.array([
        [int(d) % 3 != 0 and not is_power(int(d)) for d in row] for row in values
    ])
    rng = np.random.Generator(np.random.PCG64(202612210538 + j))
    ties = rng.random(values.shape)
    primes = [(k, 2 * length * k + 1) for k in range(1, 512)
              if fmpz(2 * length * k + 1).is_prime()]
    print("panel", j, "generation CPU", process_time() - start)
    start = process_time()
    scores = local_scores(length, shift, offsets, primes)
    print("scores including checks CPU", process_time() - start)

    # The actual sieve uses only candidate residues. Every intermediate fits int64.
    start = process_time()
    first = np.full(values.shape, 512)
    for k, q in primes:
        residues = (values << shift) % q
        for _ in range(j):
            residues = residues * residues % q
        first[(first == 512) & (residues == q - 1)] = k
    early, primary, deep = (eligible & (first >= k) for k in (32, 256, 512))
    print("eligible and survivors", *(int(m.sum()) for m in (eligible, early, primary, deep)))
    print("sieve CPU through k < 512", process_time() - start)

    start = process_time()
    quotas = primary.sum(axis=1) // 2
    flat = np.zeros_like(scores)
    choices = np.stack([
        select(early, early.sum(axis=1) // 2, ties, scores),
        select(primary, quotas, ties, scores),
        select(primary, quotas, ties, flat),
        select(deep, quotas, ties, flat),
    ])
    digest = sha256(choices.tobytes()).hexdigest()
    assert digest == expected_hash
    print("four rankings CPU", process_time() - start, "choice hash", digest)
    return Panel(j, shift, values, early, primary, deep, choices, rng)


def label(panel):
    """Base 3 is a nonresidue for every prime in these Proth panels."""
    start = process_time()
    labels = np.zeros_like(panel.early)
    times = np.zeros(panel.values.shape)
    replay = 0.0
    for row, col in zip(*np.where(panel.early), strict=True):
        before = process_time()
        n = (int(panel.values[row, col]) << panel.shift) ** (1 << panel.j) + 1
        assert n % 12 == 5
        if powmod(3, (n - 1) // 2, n) == n - 1:
            labels[row, col] = True
            check = process_time()
            assert pow(3, (n - 1) // 2, n) == n - 1
            replay += process_time() - check
        times[row, col] = process_time() - before
    assert not (labels & ~panel.deep).any()
    print("panel", panel.j, "label CPU including replay", process_time() - start,
          "positive replay CPU", replay)
    print("selected test CPU including replay", [float(times[m].sum()) for m in panel.choices])
    print("primes", int(labels.sum()), "quota and hits",
          [(int(m.sum()), int((labels & m).sum())) for m in panel.choices])
    return labels


def evaluate(panel):
    labels = label(panel)
    early, primary, _, deep = panel.choices
    successes = labels.sum(axis=1)
    for pool, selected in ((panel.early, early), (panel.primary, primary)):
        expected = sum(selected.sum(axis=1) * successes / pool.sum(axis=1))
        print("row-matched expectation and lift", expected, (selected & labels).sum() / expected)

    n = panel.primary.sum(axis=1)
    quota = primary.sum(axis=1)
    hits = (labels & primary).sum()
    draws = 4095
    null = panel.rng.hypergeometric(successes, n - successes, quota, size=(draws, len(n)))
    p_value = (1 + np.count_nonzero(null.sum(axis=1) >= hits)) / (draws + 1)
    rows = panel.rng.multinomial(96, np.ones(96) / 96, size=draws)
    cols = panel.rng.multinomial(64, np.ones(64) / 64, size=draws)
    observed = (rows @ (labels & primary) * cols).sum(axis=1)
    reference = ((rows * (quota / n)) @ labels * cols).sum(axis=1)
    assert (reference > 0).all()
    interval = np.quantile(observed / reference, [0.025, 0.975])
    lift = hits / sum(quota * successes / n)
    passed = (lift >= 1.10 and p_value < 0.025 and interval[0] > 1
              and hits >= (labels & deep).sum())
    print("shuffle p", p_value, "two-axis interval", interval, "passed", bool(passed))


def log_tail_bound(degree, discriminant_log, bad_prime_log, cutoff):
    """Conditional sensitivity using polynomial.md, with natural logs."""
    u = arb(cutoff).log()
    c = (1 / (2 * arb.pi()) + 2 / u) * discriminant_log + degree
    e = (degree + 1) * (1 / (8 * arb.pi()) + 2 / u**2)
    boundary = c + e * u + 2 * (1 + 1 / u) * (c + e * (u + 2))
    return (boundary / arb(cutoff).sqrt() + degree * bad_prime_log / (cutoff * u)
            + arb(degree**2) / (2 * (cutoff - degree)))


def supply():
    high = 16 * 247389 * 228725
    span = high - 16 * 237377 * 219468
    length = 1 << 23
    cutoff = 5 << 81
    ref = log_tail_bound(length, length * arb(length).log(), 0, cutoff)
    print("physical span", span, "reference log bound", ref.str(14))
    for d in range(2, 20):
        gap = int(iroot(span * 2**(d - 1) // factorial(d), d)[0])
        if gap == 0:
            print("first excluded degree for d+1 outputs", d)
            break
        width = min(span, 2**d * span // factorial(d - 1))
        height = high * (width + 1)**d * 2**d // factorial(d)
        degree = d * length
        bad = length * (2 * d - 1) * arb(d * (d + 1) * (height + 1)).log()
        disc = degree * arb(length).log() + bad
        ratio = (log_tail_bound(degree, disc, bad, cutoff) + ref).exp()
        assert ratio < arb("1.007924176")
        if d == 2:
            assert ratio < arb("1.000482913")
        print("degree, supply cap, height bits, GRH sensitivity", d, d * (gap + 1),
              height.bit_length(), ratio.str(12))


if __name__ == "__main__":
    panels = [
        freeze(3, 21, 887, 2, "8b8141ee52292ee4d6672bdde1096d9c98a990401a8babb64bcf6a0c55439b1b"),
        freeze(4, 22, 1313, 130, "b5861f2f29fa97753cf5be127f61b87cb46f7fea75495374c930550d2ed024eb"),
    ]
    for frozen in panels:
        evaluate(frozen)
    with ctx.workprec(180):
        supply()
