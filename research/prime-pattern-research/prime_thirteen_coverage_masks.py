"""Bound fixed-quota archive selection by exact 13-row feature classes."""
from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from time import process_time

from flint import fmpz
import numpy as np

from prime_thirteen_coverage import ARCHIVE, read_snapshot, top_quarter
from prime_thirteen_coverage_replay import MILLION, extended_hits, records
from prime_thirteen_directions import STEP
from prime_thirteen_exponents import segment


FIRST, LAST = 333, 450
OFFSETS = [j * STEP for j in range(-6, 7) if j]
MASK_COUNT = 1 << len(OFFSETS)


def checked_masks(block, low, high):
    """Use two sources for each site, including the edges beyond the archive."""
    start = low - 6 * STEP
    stop = high + 6 * STEP
    prime = segment(start, stop)
    known = np.zeros(len(prime), dtype=np.uint8)
    left, right = block["p"].searchsorted([max(start, FIRST * MILLION), min(stop, LAST * MILLION)])
    known[block["p"][left:right].astype(np.int64) - start] = 1
    for begin, end in ((start, FIRST * MILLION), (LAST * MILLION, stop)):
        if begin < end:
            known[begin - start:end - start] = [fmpz(x).is_prime() for x in range(begin, end)]
    assert np.array_equal(known, prime)

    a, b = block["p"].searchsorted([low, high])
    part = block[a:b]
    indices = part["p"].astype(np.int64) - start
    masks = np.zeros(len(indices), dtype=np.uint16)
    other = np.zeros_like(masks)
    for bit, delta in enumerate(OFFSETS):
        masks |= prime[indices + delta].astype(np.uint16) << bit
    for delta in reversed(OFFSETS):
        other = 2 * other + known[indices + delta]
    assert np.array_equal(masks, other)
    assert np.array_equal(np.bitwise_count(masks), part["single"])
    return part, masks


def best_quarter(sizes, members):
    """Exact optimum in one stratum, certified by a matching linear upper bound."""
    present = sizes > 0
    n, a = sizes[present], members[present]
    assert np.all(a <= n) and n.sum() < 10_000_000
    order = np.argsort(-(a / n))
    cumulative = 4 * np.cumsum(n[order])
    total = int(n.sum())
    stop = int(cumulative.searchsorted(total))
    before = order[:stop]
    pivot = order[stop]
    remaining = total - 4 * int(n[before].sum())
    assert 0 < remaining <= 4 * n[pivot]
    num, den = int(a[pivot]), int(n[pivot])
    feasible = int(a[before].sum()) + Fraction(remaining * num, 4 * den)
    # At price num/den the extra return from each group is bounded
    # by its positive surplus, regardless of the chosen probabilities.
    surplus = int(np.maximum(den * a - num * n, 0).sum())
    bound = Fraction(num * total + 4 * surplus, 4 * den)
    assert feasible == bound
    return feasible


def weighted_ceiling(classes, price):
    """Allocate the quota greedily and check all dual breakpoints for 13 scores."""
    size = sum(n for n, _, _ in classes)
    rates = [(Fraction(a + price * f, n), n) for n, a, f in classes]
    quota = Fraction(size, 4)
    remaining, best = quota, Fraction()
    for rate, n in sorted(rates, reverse=True):
        used = min(remaining, n)
        remaining -= used
        best += used * rate
    assert remaining == 0
    bound = min(t * quota + sum(max(0, (rate - t) * n) for rate, n in rates)
                for t, _ in rates)
    assert best == bound
    return best


def gap_ceiling(strata, missing):
    assert missing >= 0
    probabilities = []
    for classes in strata:
        size = sum(n for n, _, _ in classes)
        deep = sum(n - f for n, _, f in classes)
        probabilities.append(Fraction(size, 4 * deep))
    assert all(0 < c <= 1 for c in probabilities)
    b = min(probabilities)
    plain = sum(weighted_ceiling(c, Fraction()) for c in strata)
    charged = (1 - b) * missing + sum(weighted_ceiling(c, b) for c in strata)
    return plain, min(plain + missing, charged)


def transfer(totals):
    samples = np.asarray(totals)
    base, trained, deeper, quota = samples.sum(axis=0)
    rng = np.random.default_rng(202612232104)
    weights = rng.multinomial(len(samples), np.full(len(samples), 1 / len(samples)), size=19_999)
    a, b, c, _ = (weights @ samples).T
    print("Transfer slots, uniform, learned, deeper", quota, base, trained, deeper)
    print("Transfer relative to uniform and 95% interval", trained / base, np.quantile(b / a, [.025, .975]))
    print("Transfer relative to deeper and 95% interval", trained / deeper, np.quantile(b / c, [.025, .975]))


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("stream", type=Path)
    parser.add_argument("--archive", default=ARCHIVE, type=Path)
    parser.add_argument("--extension", type=Path)
    args = parser.parse_args()
    table, inventory = read_snapshot(args.archive)
    rows = records(args.stream)
    block = rows[rows["p"].searchsorted(FIRST * MILLION):]
    extension = extended_hits(block, args.extension) if args.extension else None
    position = 0
    extended_direct = Fraction()
    deep_totals = [0, 0]
    digest = sha256()
    totals = np.zeros((2, 2, MASK_COUNT), dtype=np.int64)
    training = np.zeros_like(totals)
    deeper_counts = [0, 0]
    by_band = [Fraction() for _ in range(4)]
    plain = robust = Fraction()
    evaluation = []
    start = process_time()
    for m in range(FIRST, LAST):
        low, high = m * MILLION, (m + 1) * MILLION
        part, masks = checked_masks(block, low, high)
        digest.update(masks.astype("<u2").tobytes())
        i, j = inventory.searchsorted([low, high])
        marked = np.zeros(len(part), dtype=bool)
        indices = part["p"].searchsorted(inventory[i:j])
        assert np.array_equal(part["p"][indices], inventory[i:j])
        assert (part["k"][indices] == 0).all()
        marked[indices] = True
        eligible = (part["k"] == 0) | (part["k"] > 16)
        if extension is not None:
            passed = extension[position:position + len(part)] == 0
            position += len(part)
            assert passed[marked].all()
        panel = np.zeros(4)
        strata = []
        for r, residue in enumerate((1, 3)):
            selected = eligible & (part["p"] % 4 == residue)
            labels = marked[selected]
            deep = int((part["k"][selected] == 0).sum())
            key = masks[selected]
            sizes = np.bincount(key, minlength=MASK_COUNT)
            members = np.bincount(key[labels], minlength=MASK_COUNT)
            totals[r, 0] += sizes
            totals[r, 1] += members
            deeper_counts[r] += deep
            single = part["single"][selected]
            joint = 13 * single + part["double"][selected]
            for k, feature in enumerate((single, joint)):
                n = np.bincount(feature)
                a = np.bincount(feature[labels], minlength=len(n))
                by_band[k] += best_quarter(n, a)
            rejected = part["k"][selected] > 16
            seen = np.bincount(single, minlength=13)
            found = np.bincount(single[labels], minlength=13)
            failed = np.bincount(single[rejected], minlength=13)
            strata.append([(int(seen[t]), int(found[t]), int(failed[t]))
                           for t in range(13) if seen[t]])
            by_band[2] += best_quarter(sizes, members)
            direct = Fraction(len(labels) * int(labels.sum()), 4 * deep)
            by_band[3] += direct
            if extension is not None:
                survivors = int(passed[selected].sum())
                assert 4 * survivors >= len(labels)
                extended_direct += Fraction(len(labels) * int(labels.sum()), 4 * survivors)
                deep_totals[r] += survivors
            if m < 390:
                training[r, 0] += sizes
                training[r, 1] += members
            elif m >= 391:
                train_size, train_hits = training[r]
                scores = (train_hits + 1) / (train_size + 2)
                _, ranks = np.unique(scores[key], return_inverse=True)
                chosen = top_quarter(ranks)
                panel += [labels.sum() / 4, chosen[labels].sum(), float(direct), len(labels) / 4]
        observed, allowance = gap_ceiling(strata, int(table[m, 7]) - int(j - i))
        plain += observed
        robust += allowance
        if m >= 391:
            evaluation.append(panel)

    assert totals[:, 1].sum() == len(inventory)
    assert totals[:, 0].sum() == 5_242_042
    missing = int(table[FIRST:LAST, 7].sum()) - len(inventory)
    print("All mask digest, extra untested", digest.hexdigest(), missing)
    global_mask = sum(best_quarter(n, a) for n, a in totals)
    global_deep = sum(Fraction(int(n.sum()) * int(a.sum()), 4 * d)
                      for (n, a), d in zip(totals, deeper_counts, strict=True))
    print("Class, ceiling hits, lift over uniform, direct hits, margin with gaps credited to ceiling")
    for name, optimum, control in (("D", by_band[0], by_band[3]),
                                    ("D+2D", by_band[1], by_band[3]),
                                    ("Mask", by_band[2], by_band[3]),
                                    ("Mask by residue", global_mask, global_deep)):
        print(name, float(optimum), float(4 * optimum / len(inventory)), float(control),
              float(control - optimum - missing))
    assert plain == by_band[0]
    print("D-only gap adjusted minimum direct advantage", float(by_band[3] - robust))
    if extension is not None:
        assert position == len(extension)
        extended_global = sum(Fraction(int(n.sum()) * int(a.sum()), 4 * d)
                              for (n, a), d in zip(totals, deep_totals, strict=True))
        print("Through 128, passes, matched hits, pooled hits",
              sum(deep_totals), float(extended_direct), float(extended_global))
        print("Direct margins after crediting all gaps, D, D+2D, mask, pooled mask",
              [float(extended_direct - v - missing) for v in by_band[:3]],
              float(extended_global - global_mask - missing))
    transfer(evaluation)
    print("Masks, bounds and transfer CPU", process_time() - start)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable exact comparisons")
    main()
