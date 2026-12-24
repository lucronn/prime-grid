"""Do excess counts in the 859 grid pools predict primes on disjoint products?"""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from fractions import Fraction
from hashlib import sha256
from math import expm1, log, log1p
from pathlib import Path
from time import process_time

import numpy as np

from gfn_family_four_axis import EVALUATION_TWO, split_panels
from gfn_family_four_lines import random_control, summary
from gfn_family_four_sign_temporal import direct_screen
from gfn_family_four_square_lines import strata
from gfn_family_four_transfer import member
from prime_thirteen_four_bins import M, RATES, words
from prime_thirteen_four_gaps import recover, select_half
from prime_thirteen_four_pools import FIELD, codebook, evaluate
from prime_thirteen_four_rank import PROVED, euler


SEED = 20261224963


def features(path):
    """Index all symbols by the original product rank. Reserve raw symbol 64 for edges."""
    packed, interior = words(path)
    codes, order = codebook(packed, interior)
    assigned = np.empty_like(codes)
    assigned[order] = codes
    kind = np.full(M, 2, dtype=np.int32)
    kind[interior] = assigned[interior] != packed
    assert np.bincount(kind).tolist() == [3230407, 818518, 44428]
    pools = evaluate(assigned)
    raw = np.full((4, M), 64, dtype=np.uint8)
    for i in range(4):
        raw[i, interior] = (packed >> (6*i)) & 63
    assert np.array_equal(raw[:, kind == 0], pools[:4, kind == 0])
    return pools, raw, kind


def groups(source, z, kind, seed):
    positions = source.searchsorted(z)
    assert np.array_equal(source[positions], z)
    _, group = np.unique(3*strata(z)+kind[positions], return_inverse=True)
    size = np.bincount(group)
    parts = np.split(np.argsort(group, kind="stable"), size.cumsum()[:-1])
    rng = np.random.default_rng(seed)
    for part in parts:
        rng.shuffle(part)
    return positions, group, size, parts


def fit(symbols, group, size, labels):
    """Cross-check rowwise residuals against the pool-by-stratum histogram."""
    rates = np.bincount(group[labels[0]], minlength=len(size))/size
    means = rates[group]
    result = np.empty((len(labels), len(symbols), FIELD))
    for i, key in enumerate(symbols):
        index = key.astype(np.int64)*len(size)+group
        table = np.bincount(index, minlength=FIELD*len(size)).reshape(FIELD, -1)
        assert np.array_equal(table.sum(axis=0), size)
        expected = table @ rates
        variance = table @ (rates*(1-rates))
        check = np.bincount(key, weights=means*(1-means), minlength=FIELD)
        assert np.allclose(variance, check, rtol=1e-10, atol=1e-10)
        for j, hit in enumerate(labels):
            residual = np.bincount(key[hit], minlength=FIELD)-expected
            direct = np.bincount(key, weights=hit-means, minlength=FIELD)
            assert np.allclose(residual, direct, rtol=1e-9, atol=1e-8)
            result[j, i] = residual/np.sqrt(1+variance)
    return result


def ranking_keys(symbols, model):
    score = np.zeros((len(model), symbols.shape[1]))
    for i, row in enumerate(symbols):
        score += model[:, i, row]
    return -np.rint(1e6*score).astype(np.int64)


def separate_check(source, z, raw, kind, axes):
    positions, group, size, parts = groups(source, z, kind, SEED+8)
    true, shuffled = ranking_keys(raw[:, positions], axes)
    quota = size//10
    priorities = np.empty(len(z), dtype=np.int64)
    priorities[np.concatenate(parts)] = np.arange(len(z))
    digest = sha256()
    masks = {}
    for name, key in (("directions", true), ("shuffled", shuffled), ("uniform", None)):
        mask = select_half(parts, quota, group, key)
        scores = key if key is not None else np.zeros_like(priorities)
        order = np.lexsort((priorities, scores, group))
        within = np.arange(len(z))-(size.cumsum()-size)[group[order]]
        assert np.array_equal(mask[order], within < quota[group[order]])
        masks[name] = mask
        digest.update(sha256(z[mask]).digest())
    print("Separate rows, strata, selection SHA-256", len(z), len(size), digest.hexdigest(), flush=True)
    assert digest.hexdigest() == "c51c301e7bd5d92b5c348ae83cba574ef28e1bb38380b46ef27133d9e66df7a2"
    return z, group, quota, masks


def freeze(path):
    start = process_time()
    pools, raw, kind = features(path)
    with redirect_stdout(None):
        source, train, tests, rest = split_panels(path)
    unused = rest[(source.searchsorted(rest) % 8 == 0) & ~member(rest, tests[4])]
    separate = unused[direct_screen(unused, 2)]
    combined = np.concatenate([train, *tests.values(), separate])
    assert len(np.unique(combined)) == len(combined)
    train = train[direct_screen(train, 2)]
    tests = {n: z[direct_screen(z, n)] for n, z in tests.items()}
    print("Setup and screens CPU", process_time()-start, flush=True)

    start = process_time()
    hit = np.fromiter((euler(z, 2) for z in memoryview(train)), dtype=bool, count=len(train))
    print("Training rows, positives, CPU", len(train), hit.sum(), process_time()-start)
    start = process_time()
    positions, group, size, parts = groups(source, train, kind, SEED)
    shuffled = np.empty_like(hit)
    for part in parts:
        shuffled[np.sort(part)] = hit[part]
    assert np.array_equal(np.bincount(group[hit]), np.bincount(group[shuffled]))
    model = fit(pools[:, positions], group, size, [hit, shuffled])
    axes = fit(raw[:, positions], group, size, [hit, shuffled])
    print("Fit and cross-check CPU", process_time()-start)

    digest = sha256()
    panels = {}
    for n, z in tests.items():
        start = process_time()
        positions, group, size, parts = groups(source, z, kind, SEED+n)
        score, control = ranking_keys(pools[:, positions], model)
        directions, = ranking_keys(raw[:, positions], axes[:1])
        keys = {"pools": score, "shuffled": control, "directions": directions, "uniform": None}
        for percent in (90, 10):
            quota = percent*size//100
            masks = {}
            for name, key in keys.items():
                mask = select_half(parts, quota, group, key)
                masks[name] = mask
                digest.update(sha256(z[mask]).digest())
            panels[n, percent] = z, group, quota, masks
        print("Power, rows, strata, ranking CPU", n, len(z), len(size), process_time()-start)
    print("Frozen selections SHA-256", digest.hexdigest(), flush=True)
    assert digest.hexdigest() == "75999952d1981a8bb36776d6aaee562e9d070399dd4d1b9712b0f41bd29e695e"
    check = separate_check(source, separate, raw, kind, axes)
    return panels, train[hit], rest, check


def assess(n, percent, data, positives, *, separate=False):
    rule = "directions" if separate else "pools"
    z, group, quota, masks = data
    hit = member(z, positives)
    assert np.array_equal(z[hit], positives)
    size = np.bincount(group)
    hits = np.bincount(group[hit], minlength=len(size))
    expected = hit*(quota/size)[group]
    exact = sum(Fraction(int(k)*int(h), int(m))
                for k, h, m in zip(quota, hits, size, strict=True))
    assert abs(float(exact)-expected.sum()) < 1e-8
    blocks, region = np.unique(z >> 30, return_inverse=True)
    seed = SEED+810 if separate else SEED+100*n+percent
    draws, sample = random_control(size, hits, quota, len(blocks), seed)
    print("Power, %, slots, primes, matched, blocks, random SD", n, percent, quota.sum(),
          len(positives), float(exact), len(blocks), draws.std())
    counts = {}
    for name, mask in masks.items():
        selected = hit & mask
        good = selected.sum()
        lift, lo, hi, tail = summary(region, sample, selected, expected, draws >= good)
        saving = 1-1/lift
        counts[name] = good
        print(name, "hits, missed, recall, lift, low, high, tail, saving %", good,
              len(positives)-good, good/len(positives), lift, lo, hi, tail, 100*saving)
        if name == rule:
            passes = saving >= .01 and lo > 1 and tail < .025
    advance = bool(passes and counts[rule] > max(counts["shuffled"], counts["uniform"]))
    variance = (quota*hits/size)*(1-hits/size)*(size-quota)/np.maximum(1, size-1)
    return advance, (counts["directions"], float(exact), variance.sum(), draws)


def combined(results):
    """Pool the precomputed direction counts and independent matched draws."""
    hits, means, variances, draws = zip(*results, strict=True)
    samples = np.sum(draws, axis=0)
    total = sum(hits)
    matched = sum(means)
    sd = np.sqrt(sum(variances))
    assert abs(samples.mean()-matched) < 5*sd/np.sqrt(len(samples))
    assert abs(samples.std()-sd) < .035*sd
    tail = (1+np.count_nonzero(samples >= total))/(1+len(samples))
    print("Direction panels, hits, matched, SD, draw mean and SD, lift, tail, adjusted",
          len(results), total, matched, sd, samples.mean(), samples.std(),
          total/matched, tail, min(1, 8*tail))


def supply(results):
    """Apply the larger exploratory lift to the largest possible top tenth."""
    lift = max(hits/expected for hits, expected, _, _ in results)
    p = float(RATES["nominal"])
    slots = M//10
    for ratio in (1, lift):
        chance = -expm1(slots*log1p(-p*ratio))
        print("Nominal slots, assumed lift, gross chance", slots, ratio, chance)
    print("Lift required for half", -expm1(-log(2)/slots)/p)


def evaluate_masks(panels, trained, rest, check):
    start = process_time()
    remaining = np.fromiter((z for z in memoryview(rest) if euler(z, 2)), dtype="<u8")
    complete = np.sort(np.concatenate([trained, remaining]))
    assert sha256(complete).hexdigest() == PROVED[2]
    tested = panels[2, 90][0]
    two = remaining[member(remaining, tested)]
    assert sha256(two).hexdigest() == EVALUATION_TWO
    positives = {2: two, 4: recover(panels[4, 90][0], 4)}
    print("Three digests verified, recovery CPU", process_time()-start, flush=True)
    start = process_time()
    primary = []
    top = []
    for (n, percent), data in panels.items():
        passed, direction = assess(n, percent, data, positives[n])
        if percent == 90:
            primary.append(passed)
        else:
            top.append(direction)
    print("Primary passes, advance", *primary, all(primary))
    extra = remaining[member(remaining, check[0])]
    print("Separate products at power 2")
    passed, direction = assess(2, 10, check, extra, separate=True)
    print("Advance directions", passed)
    combined(top)
    combined([*top, direction])
    supply(top)
    print("Comparisons CPU", process_time()-start)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable panel and arithmetic checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("live", type=Path, help="Published 40-bit inventory")
    parser.add_argument("--labels", action="store_true", help="Score the frozen selections")
    args = parser.parse_args()
    prepared = freeze(args.live)
    if args.labels:
        evaluate_masks(*prepared)
