"""Quarter-power classifier using canonical modular quotient signs."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from hashlib import sha256
from math import gcd
from time import process_time

import gmpy2 as mp
import numpy as np

import gfn_core_rank as core
import gfn_tail_grid as shifted
from gfn_symmetric_grid import digest


WORDS = 1 << 16
TOTALS = {4: (42_377, 5_235), 8: (202_126, 12_649), 16: (140_316, 4_399)}
# Independent common-denominator replay, indexed by (shift, degree).
FEATURE_HASH = {
    (4, 4): "f51eaebba336b22deedd66cdf255002679a91c888d29cd56a1e43f7e7bfa4c81",
    (1, 8): "84d4abf4c4fc32b42a748ed2390e7e7e0891d1cf9a3c8af0da14c086b06466d4",
    (4, 16): "a248e88538c21abdbcfb31dc3d23041157ffe42dca415a5babe87891e2662ba1",
    (1, 4): "6e3b732d3eb7434645c65d33cf1ef2f08cab03575e59873f579806f818d3ac21",
    (4, 8): "4e0e3089ce30350f97cc9f48157bf0805fc2f1af06d0d1f79ccaa6ce8ffdf1f3",
}
KEPT_HASH = {
    8: "fb34b8b6af24a4b39ab8cccc7c30fe31345a0f0a28e040f35be63e9af8085990",
    16: "fc305827329a03245d978ebd106fa8b91925cb6f09d95a91ff23b8166ee6d84f",
}
TREE_LOSS_HASH = {
    4: "23a5da6acd466a510791736d1315a6d6e1425718de2ff44ac2db18b602c6893c",
    8: "2c3c6a0f5ff7a305dff0eb2b88d80f88ac55c9d33476c42c3df3312a0e4e7dcc",
}


def signature(base, n):
    """Keep the lift of each of the last eleven transitions at quarter power."""
    odd = base // (base & -base)
    m = mp.mpz(base)**n
    modulus = m+1
    exponent = m//(2*odd**2)
    length = exponent.bit_length()-1
    remaining = length-(length+3)//4
    prefix = exponent >> remaining
    assert prefix.bit_length() > 11
    x = mp.powmod(3, prefix >> 11, modulus)
    path = []
    for i in range(10, -1, -1):
        bit = int(prefix[i])
        quotient, y = divmod((1+2*bit)*x*x, modulus)
        path.append((bit, x, quotient))
        x = y

    # One inversion suffices since (3^b x^2)^(-1) times 3^b x is x^(-1).
    inverse = mp.invert(x, modulus)
    normalized = []
    for bit, previous, quotient in reversed(path):
        normalized.append((bit, quotient*inverse % modulus))
        inverse = (1+2*bit)*previous*inverse % modulus
    last = [None, None]
    differences = []
    for bit, value in reversed(normalized):
        if last[bit] is not None:
            differences.append((value-last[bit]) % modulus)
        last[bit] = value
    ds = differences[-9:]
    assert len(ds) == 9
    minors = [(ds[i]*ds[i+2]-ds[i+1]**2) % modulus for i in range(7)]
    word = 0
    zero = False
    for i, value in enumerate(ds+minors):
        sign = mp.jacobi(value, modulus)
        if sign == 0:
            if value:
                return -2
            zero = True
        word |= int(sign < 0) << i
    return -1 if zero else word


def walsh(array):
    """Batch the unnormalized Walsh transform along the last axis."""
    result = np.ascontiguousarray(array).copy()
    width = result.shape[-1]
    assert width.bit_count() == 1
    half = 1
    while half < width:
        pairs = result.reshape(-1, 2, half)
        left, right = pairs[:, 0], pairs[:, 1]
        saved = left.copy()
        left += right
        right[:] = saved-right
        half *= 2
    return result


def fit(words, flags):
    regular = words >= 0
    counts = np.bincount(words[regular], minlength=WORDS)
    hits = np.bincount(words[regular & flags], minlength=WORDS)
    centered = counts.sum()*hits-hits.sum()*counts
    transform = walsh(centered)
    assert transform[0] == 0
    transform[np.bitwise_count(np.arange(WORDS)) > 3] = 0
    return walsh(transform)


def train(panel, words):
    start = process_time()
    flags, _ = core.classify(panel, 4)
    assert (len(flags), flags.sum()) == TOTALS[4]
    ready = process_time()
    model = fit(words, flags)
    print("Training labels and fit CPU seconds", ready-start, process_time()-ready)
    rng = np.random.default_rng(202612220711)
    shuffled = flags.copy()
    for group in np.split(np.argsort(panel.groups, kind="stable"), panel.sizes.cumsum()[:-1]):
        shuffled[group] = rng.permutation(flags[group])
    assert np.count_nonzero(flags != shuffled) > len(flags)//10
    return model, fit(words, shuffled), fit(words, planted(words))


def planted(words):
    return np.bitwise_count(words & 0x8081) % 2 == 0


def rank(panel, words, models):
    n = 1 << panel.j
    genuine, shuffled, check = models
    regular = words[words >= 0]
    accuracy = np.mean((check[regular] > 0) == planted(regular))
    assert accuracy >= .99
    start = process_time()
    tie = np.random.default_rng(202612220720+n).random(len(words))
    omissions = panel.sizes//20
    arms = {}
    for name, table in (("model", genuine), ("shuffle", shuffled)):
        scores = table[words]
        scores[words == -2] = table.min()-1
        scores[words == -1] = table.max()+1
        order = np.lexsort((tie, scores, panel.groups))
        discard = core.select(order, panel.groups, omissions)
        keep = np.ones(len(words), dtype=bool)
        keep[discard] = False
        arms[name] = np.flatnonzero(keep)
        if name == "model":
            print("Prediction CPU seconds", process_time()-start)
    random = np.lexsort((tie, panel.groups))
    quota = panel.sizes-omissions
    arms["random"] = core.select(random, panel.groups, quota)
    arms["deeper"] = core.select(random[panel.deeper[random]], panel.groups, quota)
    for name, ids in arms.items():
        used = np.bincount(panel.groups[ids], minlength=len(quota))
        assert np.all(used <= quota) and (name == "deeper" or np.array_equal(used, quota))
    checksum = digest(panel.values[arms["model"]])
    assert checksum == KEPT_HASH[n]
    print("Frozen power, planted accuracy, model-kept digest", n, accuracy, checksum)
    return arms


def panel_words(panel, shift):
    n = 1 << panel.j
    start = process_time()
    words = np.fromiter((signature(d << shift, n) for d in panel.values.tolist()),
                        dtype="<i4", count=len(panel.values))
    checksum = sha256(words).hexdigest()
    assert checksum == FEATURE_HASH[shift, n]
    print("Power, feature CPU seconds, nonunit, zero and word digest", n, process_time()-start,
          (words == -2).sum(), (words == -1).sum(), checksum, flush=True)
    return words


def odd_parts(values):
    return values >> np.bitwise_count((values & -values)-1)


def prepare():
    start = process_time()
    with redirect_stdout(None):
        small, _, large = shifted.populations()
        _, middle = core.populations()
        panels = (shifted.prepare(2, small, 0), core.prepare(3, middle, 0),
                  shifted.prepare(4, large, 0))
    values = np.concatenate([p.values for p in panels])
    odd = odd_parts(values)
    assert len(np.unique(odd)) == len(values)
    print("Disjoint inputs and preparation CPU seconds", len(values), process_time()-start)
    tests = []
    for panel, shift in zip(panels, (4, 1, 4), strict=True):
        n = 1 << panel.j
        assert len(panel.values) == TOTALS[n][0]
        words = panel_words(panel, shift)
        if n == 4:
            models = train(panel, words)
        else:
            tests.append((panel, shift, words, rank(panel, words, models)))
    return tests


def loss_check(panel, positives, lost, omissions, seed):
    sizes = panel.sizes
    expected = positives*omissions/sizes
    rng = np.random.default_rng(seed)
    shape = (4095, len(sizes))
    draws = rng.hypergeometric(positives, sizes-positives, omissions, size=shape).sum(axis=1)
    p = (1+np.count_nonzero(draws <= lost.sum()))/4096
    samples = rng.integers(0, len(sizes), size=shape)
    ci = np.quantile(lost[samples].sum(axis=1)/expected[samples].sum(axis=1), [.025, .975])
    print("Expected, loss ratio, permutation p, group interval",
          expected.sum(), lost.sum()/expected.sum(), p, ci)
    return p < .025 and ci[1] < 1


def evaluate(panel, shift, words, arms):
    n = 1 << panel.j
    start = process_time()
    flags, costs = core.classify(panel, shift)
    total = int(flags.sum())
    assert (len(flags), total) == TOTALS[n] and not np.any(flags & (words == -2))
    print("Power, prime count, digest, CPU seconds", n, total, digest(panel.values[flags]),
          process_time()-start, flush=True)
    groups, sizes = panel.groups, panel.sizes
    positives = np.bincount(groups[flags], minlength=len(sizes))
    print("Full test and replay CPU seconds", costs.sum(axis=0)/1e9)
    misses = {}
    for name, ids in arms.items():
        hits = np.bincount(groups[ids[flags[ids]]], minlength=len(sizes))
        misses[name] = positives-hits
        recall = hits.sum()/total
        kept = len(ids)/len(flags)
        # Full-test arms have no checkpoint. Give the two predictors free scoring.
        work = kept+.25*(1-kept) if name in ("model", "shuffle") else kept
        print(name, "completed, primes, missed, recall, lift, ideal saving, full selected CPU times",
              len(ids), hits.sum(), total-hits.sum(), recall, recall/kept, 1-work/recall,
              costs[ids].sum(axis=0)/1e9)
    lost = misses["model"]
    significant = loss_check(panel, positives, lost, sizes//20, 202612220730+n)
    cost = 1-.75*(1-len(arms["model"])/len(flags))
    passed = (cost <= .99*(1-lost.sum()/total) and significant
              and lost.sum() <= misses["deeper"].sum())
    print("Classifier passed", passed)
    regular = words >= 0
    return np.stack([np.bincount(words[regular], minlength=WORDS),
                     np.bincount(words[regular & flags], minlength=WORDS)])


# One unit is a millionth of a percentage point. Round each leaf upward.
SCALE = 10**6


def margins(counts, n, hits):
    """Per-code contribution to 75 * fraction omitted - 99 * fraction lost."""
    jobs, positives = counts
    denominator = n*hits
    assert 100*denominator*SCALE < 2**63
    numerator = 75*hits*jobs-99*n*positives
    return (numerator*SCALE+denominator-1)//denominator


def submasks(masks, depth):
    """Columns in binary order of the selected coordinates from low to high."""
    sub = np.zeros((len(masks), 1 << depth), dtype=np.int32)
    remaining = masks.copy()
    for i in range(depth):
        bit = remaining & -remaining
        sub[:, 1 << i:2 << i] = sub[:, :1 << i]+bit[:, None]
        remaining ^= bit
    assert not np.any(remaining)
    return sub


def projections(spectra, masks, depth):
    """Restrict the transform to the subspace before inverting."""
    support = submasks(masks, depth)
    result = walsh(spectra[..., support])
    assert not np.any(result % (1 << depth))
    return result >> depth


def tree_bound(masks, gains, width, depth, levels=None):
    """A leaf may omit every regular item in it or keep all of them."""
    weights = np.bitwise_count(np.arange(1 << width))
    payoff = np.maximum(0, gains)
    for d in range(depth, 0, -1):
        if levels is not None:
            levels[d] = masks, payoff
        parents = np.flatnonzero(weights == d-1)
        best = np.zeros((len(parents), 1 << (d-1)), dtype=np.int64)
        # Each child mask with d signs supplies d possible last queries.
        # Removing its j-th sign pairs columns differing at that bit.
        for j in range(d):
            reduced = masks ^ selected_bit(masks, j)
            row = np.searchsorted(parents, reduced)
            branches = payoff.reshape(len(masks), -1, 2, 1 << j)
            values = branches.sum(axis=2).reshape(len(masks), -1)
            assert np.all(values >= 0)
            np.maximum.at(best, row, values)
        masks, payoff = parents, best
    return int(payoff[0, 0])


def selected_bit(masks, j):
    remaining = masks.copy()
    for _ in range(j):
        remaining &= remaining-1
    return remaining & -remaining


def recover_policy(levels, optimum):
    """Backtrack the best query at each reached node, breaking ties by bit index."""
    discard = np.zeros(WORDS, dtype=bool)

    def descend(depth, mask, code, ids, target):
        if target == 0:
            return
        if depth == len(levels):
            discard[ids] = True
            return
        masks, values = levels[depth+1]
        for i in range(16):
            bit = 1 << i
            if mask & bit:
                continue
            row = np.searchsorted(masks, mask | bit)
            place = 1 << (mask & (bit-1)).bit_count()
            low = (code % place)+2*(code-code % place)
            high = low+place
            a, b = map(int, values[row, [low, high]])
            if a+b == target:
                left = ids & bit == 0
                descend(depth+1, mask | bit, low, ids[left], a)
                descend(depth+1, mask | bit, high, ids[~left], b)
                return
        raise AssertionError("Missing maximizing split")

    descend(0, 0, 0, np.arange(WORDS), optimum)
    return discard


def fit_trees(histograms):
    """Use an exact common denominator and the same 3:1 weights for both policies."""
    start = process_time()
    spectra = walsh(np.stack(histograms))
    masks = np.flatnonzero(np.bitwise_count(np.arange(WORDS)) == 8)
    n1, k1 = TOTALS[8]
    n2, k2 = TOTALS[16]
    divisor = gcd(n1*k1, 3*n2*k2)
    factors = (3*n2*k2//divisor, n1*k1//divisor)
    expected = {
        55: "bacb650e6bba0b2660cedfb4d7c7377dac87c5bfa59350e3e436945c9dd2ec4a",
        75: "47908246a319d0a852b39860913586bc77cbaa18f14582199944bde8dee36414",
    }
    policies = {}
    for weight, target in expected.items():
        gains = np.zeros((len(masks), 256), dtype=np.int64)
        for i in range(0, len(masks), 128):
            chunk = slice(i, i+128)
            projected = projections(spectra, masks[chunk], 8)
            limit = 0
            for (count, hits), n, factor in zip(projected, (8, 16), factors, strict=True):
                jobs, primes = TOTALS[n]
                margin = weight*primes*count-99*jobs*hits
                limit += int(np.max(np.abs(margin)))*factor
                assert limit < 2**63
                gains[chunk] += margin*factor
        levels = {}
        optimum = tree_bound(masks, gains, 16, 8, levels)
        policy = recover_policy(levels, optimum)
        del levels, gains
        checksum = sha256(np.flatnonzero(policy).astype("<u2")).hexdigest()
        print("Tree weight, exact regular objective numerator, omitted codes, digest",
              weight, optimum, policy.sum(), checksum)
        assert checksum == target
        for n, (counts, positives) in zip((8, 16), histograms, strict=True):
            jobs, hits = TOTALS[n]
            # Every irregular observation in these panels is a nonzero nonunit.
            assert positives.sum() == hits
            omitted = jobs-counts[~policy].sum()
            lost = positives[policy].sum()
            saving = 1-(1-.75*omitted/jobs)/(1-lost/hits)
            print("Fitted power, omissions, lost primes, ideal saving", n, omitted, lost, saving)
        policies[weight] = policy
    print("Tree fitting CPU seconds", process_time()-start)
    return policies


def oracle_controls():
    """Compare Walsh slices and the adaptive recursion to direct enumeration."""
    from functools import cache

    width = 6
    ids = np.arange(1 << width)
    cases = 0
    for seed in range(5):
        profit = np.random.default_rng(seed).integers(-10, 11, size=len(ids))

        @cache
        def direct(mask, bits, left):
            if left == 0:
                return max(0, int(profit[ids & mask == bits].sum()))
            return max(direct(mask | bit, bits, left-1)+direct(mask | bit, bits | bit, left-1)
                       for bit in (1 << j for j in range(width)) if not mask & bit)

        for depth in range(1, width+1):
            masks = ids[np.bitwise_count(ids) == depth]
            costs = projections(walsh(profit), masks, depth)
            for mask, row in zip(masks, costs, strict=True):
                literal = [profit[ids & mask == code].sum() for code in ids if code & mask == code]
                assert np.array_equal(row, literal)
                cases += len(row)
            assert tree_bound(masks, costs, width, depth) == direct(0, 0, depth)
    print("Literal leaf and decision-tree comparisons", cases, 5*width)


def transfer(policies):
    start = process_time()
    with redirect_stdout(None):
        early, late = core.populations()
        small, middle, large = shifted.populations()
        panels = core.prepare(2, early, 0), shifted.prepare(3, middle, 0)
    raw = np.concatenate([data[0] for data in (early, late, small, middle, large)])
    assert len(np.unique(odd_parts(raw))) == len(raw)
    print("Transfer preparation and disjointness CPU seconds", process_time()-start)
    cases = zip(panels, (1, 4), (244_004, 87_841), (29_986, 5_507), strict=True)
    for panel, shift, rows, hits in cases:
        assert len(panel.values) == rows
        n = 1 << panel.j
        words = panel_words(panel, shift)
        start = process_time()
        drop = {w: (words == -2) | ((words >= 0) & policy[words]) for w, policy in policies.items()}
        print("Table lookup CPU seconds", process_time()-start)
        for name, mask in drop.items():
            print("Tree, omitted, digest", name, mask.sum(), digest(panel.values[mask]))
        bins = len(panel.sizes)
        lost_counts = np.bincount(panel.groups[drop[55]], minlength=bins)
        priorities = np.random.default_rng(202612220760+n).random(rows)
        order = np.lexsort((priorities, panel.groups))
        uniform = core.select(order, panel.groups, lost_counts)
        start = process_time()
        flags, costs = core.classify(panel, shift)
        assert flags.sum() == hits and not np.any(flags & (words == -2))
        print("Prime count and digest, proof CPU seconds", hits,
              digest(panel.values[flags]), process_time()-start)
        print("All test and replay CPU, deeper jobs and CPU, uniform misses",
              costs.sum(axis=0)/1e9, panel.deeper.sum(), costs[panel.deeper].sum(axis=0)/1e9,
              flags[uniform].sum())
        for name, mask in drop.items():
            missed = np.bincount(panel.groups[mask & flags], minlength=bins)
            recall = 1-missed.sum()/hits
            saving = 1-(1-.75*mask.mean())/recall
            print("Tree, lost, recall, lift, ideal saving, lost primes digest", name, missed.sum(),
                  recall, recall/(1-mask.mean()), saving, digest(panel.values[mask & flags]))
            if name == 55:
                assert digest(panel.values[mask & flags]) == TREE_LOSS_HASH[n]
                positives = np.bincount(panel.groups[flags], minlength=bins)
                passed = loss_check(panel, positives, missed, lost_counts, 202612220750+n)
                print("Transfer passed", mask.mean() <= .05 and saving >= .01 and passed)


def parity_bound(spectra):
    # Use Python integers for products of the two panels' denominators.
    terms = []
    for (counts, positives), n in zip(spectra, (8, 16), strict=True):
        jobs, hits = TOTALS[n]
        terms.append((75*hits*counts-99*jobs*positives, jobs*hits))
    (first, d1), (second, d2) = terms
    coeffs = [3*int(x)*d2+int(y)*d1 for x, y in zip(first, second, strict=True)]
    largest = sorted(map(abs, coeffs[1:]), reverse=True)
    for rank in (1, 2, 3, 4):
        value = coeffs[0]+sum(largest[:(1 << rank)-1])
        print("Parity rank, regular leaf margin ceiling (%)", rank, value/(4*d1*d2*(1 << rank)))


def oracle(histograms):
    """Upper bounds in millionths of one percentage point, including irregulars."""
    start = process_time()
    oracle_controls()
    tables = np.stack(histograms)
    assert tables.shape == (2, 2, WORDS)
    assert sha256(tables.astype("<i8")).hexdigest() == (
        "8b546cd6c7b7cb4cab57183ba150d5e4c5196ed9d2581194ba8563cf0c6df800")
    spectra = walsh(tables)
    parity_bound(spectra)
    irregular = []
    for table, n in zip(tables, (8, 16), strict=True):
        jobs, hits = TOTALS[n]
        absent = jobs-int(table[0].sum())-(hits-int(table[1].sum()))
        irregular.append((75*absent*SCALE+jobs-1)//jobs)
    extra = 3*irregular[0]+irregular[1]
    print("Irregular-only ceiling (%)", extra/(4*SCALE))
    ids = np.arange(WORDS, dtype=np.int32)
    for depth in range(1, 9):
        masks = ids[np.bitwise_count(ids) == depth]
        profits = np.empty((len(masks), 1 << depth), dtype=np.int64)
        minimum = [TOTALS[8][1], TOTALS[16][1]]
        single = [0, 0]
        for start_at in range(0, len(masks), 128):
            section = slice(start_at, start_at+128)
            batch = projections(spectra, masks[section], depth)
            profits[section] = 0
            for i, (n, weight) in enumerate(((8, 3), (16, 1))):
                minimum[i] = min(minimum[i], int(batch[i, 1].min()))
                contribution = margins(batch[i], *TOTALS[n])
                profits[section] += weight*contribution
                good = np.maximum(contribution, 0).sum(axis=1)
                single[i] = max(single[i], int(good.max())+irregular[i])
        fixed = int(np.maximum(profits, 0).sum(axis=1).max())+extra
        adaptive = tree_bound(masks, profits, 16, depth)+extra
        assert adaptive >= fixed
        print("Depth, masks, minimum prime counts, fixed by panel, joint fixed, joint adaptive (%)",
              depth, len(masks), minimum, [x/SCALE for x in single],
              fixed/(4*SCALE), adaptive/(4*SCALE))
    print("Oracle CPU seconds", process_time()-start)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--labels", action="store_true",
                     help="verify both transfer panels and run the follow-up tree experiment")
    args = cli.parse_args()
    tests = prepare()
    if args.labels:
        histograms = [evaluate(*test) for test in tests]
        oracle(histograms)
        transfer(fit_trees(histograms))
