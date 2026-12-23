"""Frozen sign-ranking experiment with exact Euler labels and conditional controls."""

from collections import Counter, defaultdict
from itertools import combinations, product
from math import prod
from random import Random
from time import process_time

import numpy as np
from flint import fmpz

from prime_norm_window_wheel_quarticcodes import indices, jacobi, q, quartic, signs


SEED = 20261220369
SPLIT = 192
END = 384
RANKERS = ("linear", "pairs", "rows", "rows + linear")
CLOCK = Counter()


def primorial(primes):
    layer = list(map(fmpz, primes))
    while len(layer) > 1:
        layer = [prod(layer[i:i+2]) for i in range(0, len(layer), 2)]
    return layer[0]


def generate():
    start = process_time()
    primes = q.primes_to(1 << 19)
    limits = (1, 251, 4096, 1 << 17, 1 << 19)
    stages = [primorial(p for p in primes if lo < p <= hi) for lo, hi in zip(limits, limits[1:])]
    CLOCK["prime products"] = process_time()-start
    rng = Random(SEED)
    training, holdout = [], []
    for a in range(64, END):
        arm = "train" if a < SPLIT else "held"
        start = process_time()
        pool = []
        for v in q.VS:
            n = quartic(v, (-2)**a)
            assert n % 24 == 17 and (n-1) & -(n-1) == 1 << (2*a)
            number = fmpz(n)
            if all(number.gcd(stage) == 1 for stage in stages[:3]):
                pool.append((v, n))
        rng.shuffle(pool)
        CLOCK[arm+" TF17"] += process_time()-start
        group = []
        for v, n in pool:
            start = process_time()
            code = signs(v, a)
            assert code is not None
            CLOCK[arm+" signs"] += process_time()-start
            start = process_time()
            direct = 0
            for _, e in indices(a):
                for epsilon in (1, -1):
                    symbol = jacobi((-2)**e-epsilon, n)
                    assert symbol
                    direct = 2*direct+(symbol < 0)
            assert direct == code
            CLOCK["direct signs"] += process_time()-start
            group.append((a, v, n, code))
        (training if a < SPLIT else holdout).append((a, group))
    return training, holdout, stages[-1]


def labels(groups, arm):
    unique = set()
    marked, times = {}, {}
    for a, group in groups:
        for _, v, n, _ in group:
            assert n not in unique
            unique.add(n)
            start = process_time()
            positive = bool(pow(fmpz(3), (n-1)//2, fmpz(n)) == n-1)
            times[a, v] = process_time()-start
            if positive:
                start = process_time()
                assert pow(6, (n-1)//2, n) == n-1
                CLOCK[arm+" base 6"] += process_time()-start
            marked[a, v] = positive
    CLOCK[arm+" base 3"] = sum(times.values())
    empty = sum(not g for _, g in groups)
    single = [(a, g[0][1]) for a, g in groups if len(g) == 1]
    print(arm, "raw, survivors, primes, empty, single, primes among singles",
          len(groups)*len(q.VS), len(unique), sum(marked.values()), empty, len(single),
          sum(marked[item] for item in single))
    return marked, times


def design(groups):
    records, slices = [], []
    for a, group in groups:
        if len(group) >= 2:
            slices.append((a, slice(len(records), len(records)+len(group))))
            records.extend(group)
    bits = np.array([[1-2*((code >> i)&1) for i in reversed(range(24))]
                     for a, v, n, code in records], dtype=float)
    rows = np.eye(82)[[2*q.VS.index(v)+a%2 for a, v, n, code in records]]
    first, second = np.triu_indices(24, 1)
    matrices = (bits, np.column_stack((bits, bits[:, first]*bits[:, second])),
                rows, np.column_stack((rows, bits)))
    designs = []
    for matrix in matrices:
        centered = matrix.copy()
        for _, region in slices:
            centered[region] -= centered[region].mean(axis=0)
        designs.append(centered)
    return records, slices, bits, designs


def responses(data, labels_by_pair):
    return np.array([labels_by_pair[a, v] for a, v, _, _ in data[0]], dtype=float)


def linear_operator(matrix):
    gram = matrix.T@matrix
    gram.flat[::len(gram)+1] += len(matrix)/2
    return np.linalg.solve(gram, matrix.T)


def select(train, test, truth, deeper):
    y = responses(train, truth)
    permuted = y.copy()
    rng = np.random.default_rng(SEED)
    for _, region in train[1]:
        y[region] -= y[region].mean()
        permuted[region] = rng.permutation(y[region])
    scores = {"uniform": np.zeros(len(test[0]))}
    start = process_time()
    scores["TF19"] = np.array([int(fmpz(n).gcd(deeper) == 1) for _, _, n, _ in test[0]])
    CLOCK["extra sieve"] = process_time()-start
    for name, x, z in zip(RANKERS, train[3], test[3], strict=True):
        start = process_time()
        operator = linear_operator(x)
        scores[name] = z@(operator@y)
        CLOCK["fit "+name] = process_time()-start
        if name == "linear":
            scores["shuffled"] = z@(operator@permuted)
    picks = {name: np.array([s.start+np.argmax(score[s]) for _, s in test[1]])
             for name, score in scores.items()}
    print("TF19 extra strikes, no available group", int(sum(1-scores["TF19"])),
          sum(not scores["TF19"][s].any() for _, s in test[1]))
    return picks


def distribution(margins, odds=1.):
    probabilities = np.array([1.])
    expected = 0.
    for n, k in margins:
        if not k:
            continue
        prob = odds*k/(n-k+odds*k)
        probabilities = np.convolve(probabilities, (1-prob, prob))
        expected += prob
    return probabilities, expected


def conditional_interval(margins, hits, expected):
    endpoints = []
    for lower in (True, False):
        left, right = -55., 55.
        for _ in range(55):
            center = (left+right)/2
            mass, mean = distribution(margins, 2.**center)
            increase = mass[hits:].sum() < .025 if lower else mass[:hits+1].sum() > .025
            if increase:
                left = center
            else:
                right = center
        endpoints.append(round(mean/expected, 4))
    return endpoints


def row_conditioned(test, y, selected):
    full = Counter({0: 1})
    for parity in (0, 1):
        totals = Counter(v for i, (a, v, _, _) in enumerate(test[0]) if a%2 == parity and y[i])
        axes = sorted(totals)
        possible = []
        for (a, s), pick in zip(test[1], selected):
            k = int(sum(y[s]))
            if a%2 != parity or not k:
                continue
            available = [v for _, v, _, _ in test[0][s] if v in totals]
            chosen = test[0][pick][1]
            options = [(tuple(int(v in subset) for v in axes), int(chosen in subset))
                       for subset in combinations(available, k)]
            possible.append(options)
        states = {(tuple(totals[v] for v in axes), 0): 1}
        for options in sorted(possible, key=len):
            after = Counter()
            for (remaining, hits), weight in states.items():
                for use, hit in options:
                    new = tuple(x-y for x, y in zip(remaining, use))
                    if min(new, default=0) >= 0:
                        after[new, hits+hit] += weight
            if len(after) > 100000:
                print("row recursion state cap")
                return
            states = after
        combined = Counter()
        for (remaining, hits), weight in states.items():
            assert not any(remaining)
            for old, count in full.items():
                combined[old+hits] += weight*count
        full = combined
    observed = int(sum(y[selected]))
    count = sum(full.values())
    print("row-conditioned configurations, distribution, expectation, upper tail",
          count, sorted(full.items()), sum(i*n for i, n in full.items())/count,
          sum(n for i, n in full.items() if i >= observed)/count)


def audit(test, truth, picks, deeper):
    y = responses(test, truth)
    denominators, numerators = 1, [1]
    tf19 = 0.
    for _, s in test[1]:
        n = s.stop-s.start
        k = int(sum(y[s]))
        deep = [fmpz(n).gcd(deeper) == 1 for a, v, n, code in test[0][s]]
        assert all(keep or not prime for keep, prime in zip(deep, y[s]))
        tf19 += k/(sum(deep) or n)
        numerators = [(n-k)*a+k*b for a, b in zip(numerators+[0], [0]+numerators)]
        denominators *= n
    observed = int(sum(y[picks["linear"]]))
    print("TF19 random expectation and exact linear upper tail",
          tf19, sum(numerators[observed:])/denominators)
    print("same as linear picks",
          {key: int(sum(values == picks["linear"])) for key, values in picks.items()})


def assess(test, truth, times, picks):
    y = responses(test, truth)
    a_values = np.array([a for a, _ in test[1]])
    margins = [(s.stop-s.start, int(sum(y[s]))) for _, s in test[1]]
    mass, expected = distribution(margins)
    rates = np.array([k/n for n, k in margins])
    blocks = (a_values-SPLIT)//16
    samples = np.random.default_rng(SEED+2).integers(12, size=(4096, 12))
    baseline = np.bincount(blocks, rates, minlength=12)[samples].sum(axis=1)
    print("eligible survivors, attempts, primes, expected, first and second half expected",
          len(y), len(margins), int(sum(y)), expected, rates[a_values < 288].sum(),
          rates[a_values >= 288].sum())
    print("eligible base-three seconds", sum(times[a, v] for a, v, _, _ in test[0]))
    for name, indices_chosen in picks.items():
        outcomes = y[indices_chosen]
        hits = int(sum(outcomes))
        elapsed = sum(times[test[0][i][:2]] for i in indices_chosen)
        boot = np.bincount(blocks, outcomes, minlength=12)[samples].sum(axis=1)
        interval = np.quantile(boot[baseline > 0]/baseline[baseline > 0], [.025, .975])
        print(name, "hits, halves, lift, recall, tail, conditional and block intervals, CPU",
              hits, int(outcomes[a_values < 288].sum()), int(outcomes[a_values >= 288].sum()),
              round(hits/expected, 5), round(hits/sum(y), 5), round(mass[hits:].sum(), 7),
              conditional_interval(margins, hits, expected), interval.round(4).tolist(), round(elapsed, 6))
    row_conditioned(test, y, picks["linear"])
    return mass


def planted(train, test, y_train, y_test, mass):
    rng = np.random.default_rng(SEED+1)
    repeats = 512

    def alternatives(data, y):
        synthetic = np.zeros((len(y), repeats))
        for _, s in data[1]:
            k = int(sum(y[s]))
            if k == 0:
                continue
            options = list(combinations(range(s.start, s.stop), k))
            weights = np.array([16.**sum(data[2][i, 12] < 0 for i in subset) for subset in options])
            chosen = rng.choice(len(options), size=repeats, p=weights/weights.sum())
            synthetic[np.asarray(options)[chosen], np.arange(repeats)[:, None]] = 1.
        return synthetic

    training = alternatives(train, y_train)
    held = alternatives(test, y_test)
    for _, s in train[1]:
        training[s] -= training[s].mean(axis=0)
    scores = test[3][0]@(linear_operator(train[3][0])@training)
    hits = np.zeros(repeats, dtype=int)
    for _, s in test[1]:
        best = s.start+scores[s].argmax(axis=0)
        hits += held[best, np.arange(repeats)].astype(int)
    tails = mass[::-1].cumsum()[::-1]
    print("planted 16x mean hits, threshold, passes, repeats", hits.mean(),
          np.flatnonzero(tails <= .0125).tolist()[:1], sum(tails[hits] <= .0125), repeats)


def main():
    training, held, deeper = generate()
    train_labels, _ = labels(training, "train")
    start = process_time()
    train, test = design(training), design(held)
    CLOCK["feature matrices"] = process_time()-start
    print("training survivors and selected exponent count", len(train[0]), len(train[1]))
    for grouped in (False, True):
        codes = [{(v, a%2, code) if grouped else code for a, v, _, code in data[0]}
                 for data in (train, test)]
        print("code overlap with rows", grouped, len(codes[0]), len(codes[1]), len(set.intersection(*codes)))
    common = set.intersection(*codes)
    print("overlap identities", [(a, v, code) for data in (train, test)
                                  for a, v, n, code in data[0] if (v, a%2, code) in common])
    picks = select(train, test, train_labels, deeper)
    held_labels, times = labels(held, "held")
    audit(test, held_labels, picks, deeper)
    mass = assess(test, held_labels, times, picks)
    planted(train, test, responses(train, train_labels), responses(test, held_labels), mass)
    print("CPU", {name: round(value, 6) for name, value in CLOCK.items()})


if __name__ == "__main__":
    main()
