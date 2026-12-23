"""Rank by unstruck neighbors of the Mersenne value and test residue collisions."""

from argparse import ArgumentParser
from fractions import Fraction
from math import gcd, lcm, prod
from pathlib import Path
from time import process_time

import numpy as np
from flint import fmpz

from prime_thirteen_compatibility import CENTER
from prime_thirteen_coverage import (
    REPORTS, exact_upper_tail, quarter_law, summarize, top_quarter,
)
from prime_thirteen_coverage_masks import best_quarter
from prime_thirteen_coverage_replay import MILLION, RANGES, extended_hits, records
from prime_thirteen_mersenne_rows import PERIOD, PRIMES, STEP


RULES = ("uniform", "neighbors of N", "neighbors of p", "through 32", "reverse N")
OFFSETS = [j * STEP for j in range(-6, 7) if j]
FIXED = 4 * 3 * 5 * 7 * 11
UNITS = [u for u in range(PERIOD) if gcd(u, PERIOD) == 1]


def mask_table():
    """Bit j records a neighbor with no divisor through 43. All offsets are even."""
    assert PERIOD % FIXED == 0 and len(UNITS) == 5_760
    assert all(z % 2 == 0 for z in OFFSETS)
    offsets = np.array(OFFSETS)
    keep = np.ones((PERIOD, len(OFFSETS)), dtype=bool)
    for q in PRIMES:
        residues = []
        value = 1
        while not residues or value != 1:
            residues.append(value)
            value = (value * 2) % q
        assert PERIOD % len(residues) == 0
        clear = (np.array(residues)[:, None] - 1 + offsets) % q != 0
        keep &= np.tile(clear, (PERIOD // len(residues), 1))

    # Independent powering modulo the product checks the position of each strike.
    modulus = prod(PRIMES)
    assert pow(2, PERIOD, modulus) == 1
    for u in UNITS:
        n = pow(2, u, modulus) - 1
        assert all(bool(ok) == (gcd(n + z, modulus) == 1)
                   for z, ok in zip(OFFSETS, keep[u], strict=True))
    masks = keep @ (1 << np.arange(len(OFFSETS)))
    assert np.array_equal(np.bitwise_count(masks), keep.sum(axis=1))
    return masks


def ceiling(feature, passed):
    sizes = np.bincount(feature)
    members = np.bincount(feature[passed], minlength=len(sizes))
    return best_quarter(sizes, members)


def pooled_ceiling(rows, hits):
    """Without million-specific quotas use all 5,760 classes, split by p modulo four."""
    best, direct = Fraction(), Fraction()
    p = rows["p"]
    for r in (1, 3):
        select = (p % 4 == r) & ((hits == 0) | (hits > 16))
        passed = hits[select] == 0
        best += ceiling(p[select] % PERIOD, passed)
        # Direct picks uniformly within the through-32 passes in each group.
        deep = int(np.count_nonzero(rows["k"][select] == 0))
        assert deep * 4 >= len(passed)
        direct += Fraction(int(passed.sum()) * len(passed), 4 * deep)
    print("Pooled ceiling and direct", float(best), float(direct))


def compare(rows, limits, masks, extension=None):
    historical = extension is None
    low, high = limits
    hits = rows["k"] if historical else extension
    labels = np.array([p for p in REPORTS if low <= p < high])
    totals, main, fixed, reverse = [], [], [], []
    bounds = [Fraction(), Fraction(), Fraction()]
    pool, targets, tied, struck = 0, 0, 0, 0
    lookup = np.bitwise_count(masks)
    maximum = lookup[UNITS].max()
    for m in range(low // MILLION, high // MILLION):
        a, b = rows["p"].searchsorted([m * MILLION, (m + 1) * MILLION])
        block = rows[a:b]
        k = hits[a:b]
        passed = ((k == 0) | (k > 16)) & (block["p"] != CENTER)
        part = block[passed]
        x = part["p"]
        score = lookup[x % PERIOD]
        target = np.isin(x, labels) if historical else (k[passed] == 0)
        assert not part["k"][target].any()
        pool += len(x)
        targets += int(target.sum())
        tied += int((score == maximum).sum())
        struck += int(((score == maximum) & (k[passed] != 0)).sum())
        sums = np.zeros((len(RULES), 2))
        for r in (1, 3):
            ix = np.flatnonzero(x % 4 == r)
            positive = target[ix]
            local = score[ix]
            values = x[ix].astype(float)
            work = (values / MILLION) ** 2 * np.log2(values)
            choices = (
                np.full(len(ix), 0.25),
                top_quarter(local),
                top_quarter(part["single"][ix]),
                top_quarter((part["k"][ix] == 0).astype(int)),
                top_quarter(len(OFFSETS) - local),
            )
            for j, weights in enumerate(choices):
                sums[j, 0] += weights[positive].sum()
                sums[j, 1] += weights @ work
            if not historical:
                joint = (len(OFFSETS) + 1) * local + part["single"][ix]
                features = local, joint, masks[x[ix] % PERIOD]
                for j, feature in enumerate(features):
                    bounds[j] += ceiling(feature, positive)
            elif positive.any():
                assert positive.sum() == 1
                report = int(x[ix][positive][0])
                value = int(local[positive][0])
                main.append(quarter_law(local, value))
                reverse.append(quarter_law(len(OFFSETS) - local, len(OFFSETS) - value))
                same = x[ix] % FIXED == report % FIXED
                fixed.append(quarter_law(local[same], value))
        totals.append(sums)
    print("Historical, pool, targets, max score, tied, struck by end",
          historical, pool, targets, maximum, tied, struck)
    totals = np.array(totals)
    expected = summarize(totals, 202612232321 if historical else 202612232322, RULES)
    assert expected[0] == targets / 4 and tied > 0
    if historical:
        assert len(main) == len(fixed) == targets == len(labels) == 20
        assert abs(float(sum(v for v, _ in main)) - expected[1]) < 1e-10
        assert abs(float(sum(v for v, _ in reverse)) - expected[-1]) < 1e-10
        for key, laws in [(4, main), (FIXED, fixed), ("4 reverse", reverse)]:
            print("Modulus, hits, upper tail", key, float(sum(v for v, _ in laws)),
                  float(exact_upper_tail(laws)))
    else:
        print("Expected later rejections by rule", pool / 4 - expected)
        print("Ceilings N count, both counts, N mask", [float(v) for v in bounds])
        assert bounds[0] <= bounds[1] and bounds[0] <= bounds[2]
        assert float(bounds[0]) >= max(expected[1], expected[-1]) - 1e-8


def direct_passes(k, cutoff):
    deeper = (k == 0) | (k > cutoff)
    n = len(k)
    d = int(deeper.sum())
    assert 4 * d >= n
    expected = Fraction(n * int((k == 0).sum()), 4 * d)
    weights = top_quarter(deeper.astype(int))
    assert abs(weights[k == 0].sum() - float(expected)) < 1e-8
    return expected


def exposure_ranks(start_cut):
    """Fewer eligible positions, weighted by 1/k, get higher priority."""
    scale = lcm(*range(start_cut + 1, 129))
    risks = {}
    for r in range(FIXED):
        if gcd(r, FIXED) != 1:
            continue
        risk = 0
        for k in range(start_cut + 1, 129):
            q = 2 * k * r + 1
            if q % 8 in (1, 7) and gcd(q, FIXED // 4) == 1:
                risk += scale // k
        risks[r] = risk
    priorities = {value: i for i, value in enumerate(sorted(set(risks.values()), reverse=True))}
    ranks = np.full(FIXED, -1)
    for r, risk in risks.items():
        ranks[r] = priorities[risk]
    return ranks


def matched_passes(residue, success, table):
    """Six possible classes modulo PERIOD compete within a fixed residue modulo FIXED."""
    score = table.reshape(-1, FIXED)
    size = np.bincount(residue, minlength=PERIOD).reshape(score.shape)
    above = (size[:, None] * (score[:, None] > score[None, :])).sum(axis=0)
    tied = (size[:, None] * (score[:, None] == score[None, :])).sum(axis=0)
    quota = size.sum(axis=0) / 4
    share = np.clip((quota - above) / np.maximum(tied, 1), 0, 1)
    assert np.allclose((size * share).sum(axis=0), quota, rtol=0, atol=1e-10)
    weights = share.ravel()[residue]
    # Check one nonempty stratum against direct sorting in each evaluation panel.
    group = residue % FIXED == residue[0] % FIXED
    _, ranks = np.unique(table[residue[group]], return_inverse=True)
    assert np.allclose(weights[group], top_quarter(ranks), rtol=0, atol=1e-12)
    return float(weights[success].sum())


def transfer(rows, hits, masks, start_cut, direct_cut, seed):
    """Fit only on earlier millions. All labels mean passage through k = 128."""
    p = rows["p"]
    training = np.zeros((2, 2, 1 << len(OFFSETS)), dtype=np.int64)
    full_direct = Fraction()
    panels = []
    exposure = exposure_ranks(start_cut)
    for m in range(333, 450):
        a, b = p.searchsorted([m * MILLION, (m + 1) * MILLION])
        band = p[a:b]
        k = hits[a:b]
        eligible = (k == 0) | (k > start_cut)
        panel = np.zeros(5)
        for i, r in enumerate((1, 3)):
            select = eligible & (band % 4 == r)
            subset = k[select]
            if start_cut == 16:
                full_direct += direct_passes(subset, 64)
            residue = band[select] % PERIOD
            key = masks[residue]
            success = subset == 0
            counts, passed = training[i]
            if m < 390:
                counts += np.bincount(key, minlength=len(counts))
                passed += np.bincount(key[success], minlength=len(passed))
            elif m >= 391:
                rates = (passed + 1) / (counts + 2)
                _, ranks = np.unique(rates[key], return_inverse=True)
                selected = top_quarter(ranks)
                risk_weights = top_quarter(exposure[residue % FIXED])
                panel += [
                    success.sum() / 4,
                    selected[success].sum(),
                    float(direct_passes(subset, direct_cut)),
                    matched_passes(residue, success, rates[masks]),
                    risk_weights[success].sum(),
                ]
        if m >= 391:
            panels.append(panel)
    if start_cut == 16:
        print("Direct through 64 on full pool", float(full_direct))
    assert len(panels) == 59
    data = np.array(panels)
    rng = np.random.default_rng(seed)
    samples = rng.multinomial(len(data), np.full(len(data), 1 / len(data)), size=19_999)
    draws = samples @ data
    ratios = draws[:, 1:] / draws[:, :1]
    totals = data.sum(axis=0)
    print("Cuts, uniform, learned, direct, matched and exposure", start_cut, direct_cut, totals)
    print("Ratios to uniform, 95% bounds", totals[1:] / totals[0],
          np.quantile(ratios, [.025, .975], axis=0))


def collisions(rows, hits):
    """A single composite in a class is a counterexample to certainty for that class."""
    idx = np.flatnonzero(hits > 32)
    classes = rows["p"][idx] % PERIOD
    residues, first, counts = np.unique(classes, return_index=True, return_counts=True)
    assert residues.tolist() == UNITS and counts.min() == 21 and counts.max() == 80
    print("Hits after 32, classes, min and max hits in occupied classes",
          len(idx), len(residues), counts.min(), counts.max())
    modulus = (1 << PERIOD) - 1
    known = 136_279_841
    assert known in REPORTS
    example = None
    for u, pos in zip(residues.tolist(), idx[first].tolist(), strict=True):
        p, k = int(rows["p"][pos]), int(hits[pos])
        assert p % PERIOD == u and 33 <= k <= 128
        assert fmpz(p).is_prime()
        q = 2 * k * p + 1
        assert 1 < q and q.bit_length() + 1 < p
        assert pow(2, p, q) == 1 and pow(fmpz(2), p, fmpz(q)) == 1
        if u == known % PERIOD:
            example = p
            assert pow(2, p, modulus) == pow(2, known, modulus) == 1 << u
            assert pow(2, p + 2, modulus) != pow(2, known, modulus)
            assert pow(2, p, q + 2) != 1
            print("Known p, common residue of p, composite p, k, q", known, u, p, k, q)
    assert example == 334_339_241


def main():
    if not __debug__:
        raise RuntimeError("Enable verification assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("stream", type=Path)
    parser.add_argument("extension", type=Path)
    args = parser.parse_args()
    rows = records(args.stream)
    split = rows["p"].searchsorted(RANGES[1][0])
    prize = rows[split:]
    extension = extended_hits(prize, args.extension)
    start = process_time()
    table = mask_table()
    print("Counts by score on the unit classes", np.bincount(np.bitwise_count(table[UNITS])))
    print("Lookup construction and verification CPU seconds", process_time() - start)
    compare(rows[:split], RANGES[0], table)
    compare(prize, RANGES[1], table, extension)
    pooled_ceiling(prize, extension)
    collisions(prize, extension)
    transfer(prize, extension, table, 16, 32, 202612232323)
    transfer(prize, extension, table, 64, 96, 202612232324)


if __name__ == "__main__":
    main()
