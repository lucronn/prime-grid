"""Prospective congruence scores on a fresh, fully screened two-exponent panel."""

from collections import Counter
from functools import cache
from math import comb, exp, fsum, gcd, log, log1p, prod
from random import Random
from time import process_time

import numpy as np
from flint import ctx, fmpz
from gmpy2 import gcd as mp_gcd
from gmpy2 import is_prime, mpz, powmod, primorial

from grid_parallel_pelldiskmiddenserectangle import SIDE, A, B, prime_range
from grid_parallel_pelldiskmiddenserectmore import LIMIT
from grid_parallel_pelldiskmiddenserectrate import order

END = LIMIT + 2**21
# Previous period-screen and smooth-hit divisors above the current trial limit.
EXCEPTIONS = (32_295_661, 32_397_061, 102_036_673)
BRANCH_COUNTS = (3_562_597, 2_932_124)
DENOMINATOR = 2**48
SLOPES = (3, 5, 7, 11, 13, 17, 19, 23, 29, 31)


def order_rule(p):
    if p % 3 != 1:
        return None
    if p % 4 == 1 and pow(-12, (p - 1) // 4, p) != 1:
        return None
    factors = [int(q) for q, _ in fmpz(p - 1).factor()]
    d, e = order(4, p, factors), order(-3, p, factors)
    common = gcd(d, e)
    mx, my = d // common, e // common
    if not (mx % 2 and my % 2):
        return None
    if common % 3 == 0 and mx % 3 and my % 3:
        return None
    phi = common
    for q in factors:
        if common % q == 0:
            phi -= phi // q
    return d, e, mx, my, phi


def unit_controls():
    checked = 0
    for p in prime_range(5, 383):
        rule = order_rule(p)
        if rule is None:
            continue
        d, e, mx, my, phi = rule
        common = gcd(d, e)
        units = [i for i in range(1, common + 1) if gcd(i, common) == 1]
        assert len(units) == phi
        for v in units:
            if common % 4 == 0 and my * v % 4 != 1:
                continue
            target = pow(-3, -my * v, p)
            assert sum(pow(4, mx * u, p) == target for u in units) == 1
            checked += 1
    print("Unit-residue controls", checked)


@cache
def axis_counts(start, stride, multiplier):
    """Counts of multiples in an exponent axis, split by divisibility by three."""

    def count(step):
        first = -start * pow(stride, -1, step) % step
        return (SIDE + step - first - 1) // step

    total = count(multiplier)
    third = total if multiplier % 3 == 0 else count(3 * multiplier)
    return third, total - third


def prize_bound_and_rules():
    primes = prime_range(LIMIT + 1, END)
    rules = []
    stop = 0
    for p in primes:
        rule = order_rule(p)
        if rule is None:
            continue
        _, _, mx, my, phi = rule
        x3, x_other = axis_counts(A // 2, 2, mx)
        y3, y_other = axis_counts(B, 4, my)
        possible = min(BRANCH_COUNTS[0], x3 * y_other) + min(
            BRANCH_COUNTS[1], x_other * y3
        )
        stop += (possible * DENOMINATOR + phi - 1) // phi
        rules.append(rule)
    population = sum(BRANCH_COUNTS) * DENOMINATOR
    assert 0 <= stop < population
    print(
        "Next interval primes, eligible, min phi",
        len(primes),
        len(rules),
        min(r[-1] for r in rules),
    )
    print("Rounded hazard numerator", stop, "denominator", population)
    print(
        "Mean hazard upper bound, maximum predicted uplift factor",
        stop / population,
        population / (population - stop),
    )
    return rules


def batch_screen(numbers, material):
    """Reduce a common trial product by a product tree, then test each leaf."""
    levels = [numbers]
    while len(levels[-1]) > 1:
        nodes = levels[-1]
        level = [a * b for a, b in zip(nodes[::2], nodes[1::2])]
        if len(nodes) % 2:
            level.append(nodes[-1])
        levels.append(level)
    residues = [material % levels[-1][0]]
    for level in reversed(levels[:-1]):
        residues = [residues[i // 2] % n for i, n in enumerate(level)]
    return [mp_gcd(n, r) == 1 for n, r in zip(numbers, residues)]


def panel(a0, b0, width, height, material):
    candidates = []
    first = primorial(8192)
    for j in range(height):
        b = b0 + 4 * j
        t = mpz(3) ** b
        for i in range(width):
            a = a0 + 4 * i
            if gcd(a, b) != 1 or (a % 3 == 0) == (b % 3 == 0):
                continue
            n = (t << a) + 1
            if mp_gcd(n, first) == 1:
                candidates.append((a, b, n))
    passes = batch_screen([n for _, _, n in candidates], material)
    return [record for record, keep in zip(candidates, passes) if keep]


def labels(records):
    result = []
    for _, _, n in records:
        z = powmod(5, (n - 1) // 6, n)
        prime = (z * z - z + 1) % n == 0
        if prime:
            assert is_prime(n, 20)
        result.append(int(prime))
    return result


def size_weights(records):
    return [1 / (a * log(2) + b * log(3)) for a, b, _ in records]


def features(a, b):
    x = a // 2
    yield (0, x % 8, b % 8)
    for q in SLOPES:
        slope = x * pow(b, -1, q) % q if b % q else q
        yield q, slope


def cluster_score(training, outcomes, test):
    exposure = Counter()
    hits = Counter()
    weights = size_weights(training)
    scale = sum(outcomes) / fsum(weights)
    for (a, b, _), hit, weight in zip(training, outcomes, weights):
        for key in features(a, b):
            exposure[key] += weight * scale
            hits[key] += hit
    return [
        prod((hits[key] + 8) / (exposure[key] + 8) for key in features(a, b))
        for a, b, _ in test
    ]


def unit_score(rules, test):
    # The strike condition is separable before accounting for the final unit relation.
    xs = np.arange(395, 395 + 2 * 128, 2)
    ys = np.arange(13, 13 + 4 * 96, 4)
    logs = np.zeros((len(xs), len(ys)))
    for start in range(0, len(rules), 1024):
        d, e, mx, my, phi = np.array(rules[start : start + 1024]).T
        assert phi.min() > 1
        columns = np.gcd(xs[:, None], d) == mx
        rows = np.gcd(ys[:, None], e) == my
        logs += (columns * np.log1p(-1.0 / phi)) @ rows.T
    scores = [exp(float(logs[(a - 790) // 4, (b - 13) // 4])) for a, b, _ in test]
    for (a, b, _), score in list(zip(test, scores))[::257]:
        direct = fsum(
            log1p(-1 / phi)
            for d, e, mx, my, phi in rules
            if gcd(a // 2, d) == mx and gcd(b, e) == my
        )
        assert abs(exp(direct) - score) < 1e-12
    return scores


def frozen_quartile(scores):
    order = list(range(len(scores)))
    Random(20261220).shuffle(order)
    order.sort(key=scores.__getitem__, reverse=True)
    return set(order[: len(order) // 4])


def binomial_cdf(n, k, p):
    return fsum(comb(n, j) * p**j * (1 - p) ** (n - j) for j in range(k + 1))


def upper_limit(n, k):
    low, high = 0.0, 1.0
    for _ in range(60):
        middle = (low + high) / 2
        if binomial_cdf(n, k, middle) > 0.025:
            low = middle
        else:
            high = middle
    return high


def evaluate(name, scores, top, test, outcomes, next_pass=None):
    weights = size_weights(test)
    total = fsum(weights)
    mean = fsum(w * s for s, w in zip(scores, weights)) / total
    baseline = fsum(weights[i] for i in top) / total
    top_hits = sum(outcomes[i] for i in top)
    hits = sum(outcomes)
    predicted = fsum(weights[i] * scores[i] for i in top) / (baseline * total * mean)
    contrast = fsum(log(score / mean) for score, hit in zip(scores, outcomes) if hit)
    p = 1 - binomial_cdf(hits, top_hits - 1, baseline)
    print(name, "scores", min(scores), mean, max(scores))
    print("Top quartile, baseline share, predicted lift", len(top), baseline, predicted)
    print(
        "Top primes, observed lift, one-sided p, upper lift, log score change",
        top_hits,
        top_hits / (hits * baseline),
        p,
        upper_limit(hits, top_hits) / baseline,
        contrast,
    )
    if next_pass is None:
        return
    print("Next interval exclusions in top", sum(not next_pass[i] for i in top))
    for group in (0, 1):
        indices = [i for i, (_, b, _) in enumerate(test) if (b >= 205) == group]
        matched = [i for i in indices if i in top]
        expected = fsum(weights[i] for i in matched) / fsum(weights[i] for i in indices)
        print(
            "Half, labels, hits, selected, selected hits, reference share",
            group,
            len(indices),
            sum(outcomes[i] for i in indices),
            len(matched),
            sum(outcomes[i] for i in matched),
            expected,
        )


def replication(training, fitted, material):
    panels = []
    for a0, b0 in [(1302, 13), (790, 397)]:
        test = panel(a0, b0, 128, 96, material)
        scores = cluster_score(training, fitted, test)
        panels.append((test, scores, frozen_quartile(scores)))
    # Both selections use the original training set. Freeze before either reveal.
    print("Replication panels frozen", [len(test) for test, _, _ in panels])
    pooled, all_scores, selected, outcomes = [], [], set(), []
    for index, (test, scores, top) in enumerate(panels):
        selected.update(len(pooled) + i for i in top)
        pooled.extend(test)
        all_scores.extend(scores)
        observed = labels(test)
        outcomes.extend(observed)
        print("Replication panel, eligible, primes", index, len(test), sum(observed))
        evaluate("Replication", scores, top, test, observed)
    assert len({(a, b) for a, b, _ in pooled}) == len(pooled)
    print("Pooled replication eligible, primes", len(pooled), sum(outcomes))
    evaluate("Pooled", all_scores, selected, pooled, outcomes)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    ctx.threads = 1
    start = process_time()
    unit_controls()
    rules = prize_bound_and_rules()
    material = primorial(LIMIT) * prod(EXCEPTIONS)
    training = panel(22, 13, 192, 192, material)
    test = panel(790, 13, 128, 96, material)
    assert (len(training), len(test)) == (3546, 1155)
    assert max(a for a, _, _ in training) < min(a for a, _, _ in test)
    print(
        "Screened training, test labels and elapsed CPU",
        len(training),
        len(test),
        process_time() - start,
    )
    fitted = labels(training)
    assert sum(fitted) == 182
    print("Training prime count and CPU", sum(fitted), process_time() - start)
    scores = {
        "unit": unit_score(rules, test),
        "congruence": cluster_score(training, fitted, test),
    }
    selection = {name: frozen_quartile(values) for name, values in scores.items()}
    print("Selections frozen at CPU", process_time() - start)
    outcomes = labels(test)
    next_pass = batch_screen(
        [n for _, _, n in test], primorial(END) // primorial(LIMIT)
    )
    assert all(keep or not prime for keep, prime in zip(next_pass, outcomes))
    print(
        "Held-out primes, next exclusions and CPU",
        sum(outcomes),
        len(test) - sum(next_pass),
        process_time() - start,
    )
    for name, values in scores.items():
        evaluate(name, values, selection[name], test, outcomes, next_pass)
    replication(training, fitted, material)
    print("Total CPU", process_time() - start)
