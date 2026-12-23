"""Matched test of two fixed overlap parities, scored before computing prime labels."""

from hashlib import sha256
from time import process_time

from proth_diffusion_model import LIMIT, ctx, fmpz, np, survivors, trial_primes, truth, uniform_pmf
from proth_diffusion_overlap import section, substitute

# The primary statistic is observed/expected in the cap-two set bits.
# Cap three is secondary. Both must beat a one-sided 0.025 threshold to
# claim a joint signal. Any missed prime rules out using that bit as a sieve.
EXPS = range(253, 348, 2)
HIGH = 11
CAPS = (2, 3)
SEED = 20261219


def freeze():
    primes = trial_primes()
    primorial = fmpz.primorial_ui(LIMIT)
    groups = []
    digest = sha256()
    cost = dict.fromkeys(CAPS, 0.0)
    for m in EXPS:
        t = survivors(m, primes, primorial)
        t = t[6*t+5 < 1 << HIGH]
        columns = []
        digest.update(m.to_bytes(2, "little"))
        digest.update(len(t).to_bytes(2, "little"))
        digest.update(t.astype("<u2").tobytes())
        for cap in CAPS:
            start = process_time()
            raw = section(m-6, cap, HIGH)
            mask = substitute(raw, 1 << HIGH)
            column = np.array([bool((mask >> (6*int(i)+5)) & 1) for i in t])
            cost[cap] += process_time() - start
            columns.append(column)
            digest.update(column.tobytes())
        groups.append((m, t, columns))
    print("Frozen digest", digest.hexdigest(), "CPU seconds", cost, flush=True)
    return groups


def report(rows, rng):
    distribution = np.array([1.0])
    for n, primes, k, hits in rows:
        distribution = np.convolve(distribution, uniform_pmf(n, primes, k))
    values = np.array(rows)
    n, primes, k, hits = values.sum(axis=0)
    expected = values[:, 1] * values[:, 2] / values[:, 0]
    assert abs(distribution.sum()-1) < 1e-12
    assert abs(distribution @ np.arange(len(distribution))-expected.sum()) < 1e-8
    draws = rng.integers(len(rows), size=(20_000, len(rows)))
    lift = values[:, 3][draws].sum(axis=1)/expected[draws].sum(axis=1)
    print("Survivors, primes, selected, true hits, missed, composite picks",
          n, primes, k, hits, primes-hits, k-hits)
    print("Expected, lift, exponent bootstrap interval, permutation upper tail",
          expected.sum(), hits/expected.sum(), np.quantile(lift, (0.025, 0.975)),
          distribution[hits:].sum())


def test():
    ctx.threads = 1
    rng = np.random.default_rng(SEED)
    start = process_time()
    groups = freeze()
    results = {cap: [] for cap in CAPS}
    examples = {}
    tested = process_time()
    targets = [truth(m, t) for m, t, _ in groups]
    print("CPU seconds for labels and spot checks", process_time() - tested)
    for (m, t, columns), target in zip(groups, targets):
        for cap, chosen in zip(CAPS, columns):
            hits = int((target & chosen).sum())
            results[cap].append((len(t), int(target.sum()), int(chosen.sum()), hits))
            for actual in (False, True):
                errors = np.flatnonzero((target == actual) & (chosen != actual))
                if errors.size and (cap, actual) not in examples:
                    h = 6*int(t[errors[0]])+5
                    n = 1+(h << m)
                    assert bool(fmpz(n).is_prime()) == actual
                    examples[cap, actual] = m, h
    for cap in CAPS:
        print("Cap", cap, "false positive and missed prime (m,h)",
              examples.get((cap, False)), examples.get((cap, True)))
        report(results[cap], rng)
    print("CPU seconds", round(process_time() - start, 4))


if __name__ == "__main__":
    test()
