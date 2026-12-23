"""First discovery with a 13-row score and exact pattern collisions across sizes."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement, product
from math import comb, prod

from flint import fmpz
import numpy as np

from prime_thirteen_compatibility import CENTER
from prime_thirteen_coverage import REPORTS
from prime_thirteen_coverage_masks import OFFSETS, checked_masks
from prime_thirteen_coverage_replay import MILLION, RANGES, extended_hits, records
from prime_thirteen_euler import checked_prime, digits
from prime_thirteen_exponents import segment


def success(n, h, picks):
    """At least one of h reports in the first picks of a uniform permutation."""
    if picks >= n - h + 1:
        return Fraction(1)
    return 1 - Fraction(comb(n - picks, h), comb(n, h))


def median(n, h):
    low, high = 0, n - h + 1
    while high - low > 1:
        m = (low + high) // 2
        if 2 * success(n, h, m) >= 1:
            high = m
        else:
            low = m
    # Multiply the probabilities that each report falls outside the sample.
    for picks in (high - 1, high):
        miss = prod(Fraction(n - picks - i, n - i) for i in range(h))
        assert (2 * miss <= 1) == (picks == high)
    return high


def ranking(name, scores, p, locations):
    best = int(max(scores[locations]))
    counts = np.bincount(scores)
    before = int(sum(counts[best+1:]))
    n = int(counts[best])
    winners = p[locations[scores[locations] == best]]
    h = len(winners)
    mean = before + Fraction(n + 1, h + 1)
    chance = success(n, h, max(0, 14 - before))
    ordered = np.sort(scores)
    assert before == len(p) - ordered.searchsorted(best, side="right")
    assert before + n == len(p) - ordered.searchsorted(best)
    if before < 14:
        draws = min(n, 14 - before)
        assert chance == 1 - Fraction(comb(n - h, draws), comb(n, draws))

    # Each winning stratum has one report. Condition only on which strata win.
    lower = []
    groups = set()
    for index in locations:
        million, r = int(p[index]) // MILLION, int(p[index]) % 4
        groups.add((million, r))
        a, b = p.searchsorted([million * MILLION, (million + 1) * MILLION])
        local = scores[a:b][p[a:b] % 4 == r]
        lower.append(Fraction(int((local < best).sum()), len(local)))
    assert len(groups) == len(locations)
    print(name, "best winning score, reports", best, winners.tolist())
    print("ahead, tied, mean rank, median rank, 14 picks, tail",
          before, n, float(mean), before + median(n, h), float(chance), float(1 - prod(lower)))
    print("Population by score", counts.tolist())
    print("Reports by score", np.bincount(scores[locations], minlength=len(counts)).tolist())


def oracle(name, classes, locations):
    sizes = np.bincount(classes)
    hits = Counter(classes[locations].tolist())
    cells = [(int(sizes[i]), h) for i, h in hits.items()]
    print(name, "winning classes", len(cells))
    for picks in (1, 14):
        chance, cell = max((success(n, h, picks), (n, h)) for n, h in cells)
        print("Picks, best chance, (size, hits)", picks, float(chance), cell)
    print("Minimum picks for half, (size, hits)", min((median(n, h), (n, h)) for n, h in cells))


def check_optimum():
    """Exhaust all integer allocations to three small classes without log arithmetic."""
    cases = 0
    cells = [(n, h) for n in range(1, 5) for h in range(1, n + 1)]
    for groups in combinations_with_replacement(cells, 3):
        best = {}
        for draws in product(*(range(n+1) for n, h in groups)):
            miss = prod(Fraction(comb(n-h, j), comb(n, j))
                        for (n, h), j in zip(groups, draws, strict=True))
            size = sum(draws)
            best[size] = max(best.get(size, 0), 1 - miss)
        for size, actual in best.items():
            assert actual == max(success(n, h, size) for n, h in groups)
            cases += 1
    print("Exhaustive allocation checks", cases)


def signatures(rows):
    """Encode the primality flags, with bit zero at p − 6D. Use short segments."""
    masks = np.zeros(len(rows), dtype=np.uint16)
    for begin in range(0, len(rows), 100_000):
        block = rows[begin:begin+100_000]
        p = block["p"].astype(np.int64)
        start = int(p[0]) + min(OFFSETS)
        flags = segment(start, int(p[-1]) + max(OFFSETS) + 1)
        indices = p - start
        assert flags[indices].all()
        target = masks[begin:begin+len(block)]
        for offset in reversed(OFFSETS):
            target[:] = 2 * target + flags[indices + offset]
        assert np.array_equal(np.bitwise_count(target), block["single"])
    # The two low bits retain the residue modulo four.
    return 4 * masks + (rows["p"] % 4).astype(np.uint16)


def independent_signature(p):
    assert checked_prime(p)
    flags = [checked_prime(p + z) for z in OFFSETS]
    return 4 * sum(int(hit) << i for i, hit in enumerate(flags)) + p % 4


def verify_divisor(p, k):
    q = 2*k*p + 1
    assert 1 < q and q.bit_length() < p
    assert pow(2, p, q) == 1 and pow(fmpz(2), p, fmpz(q)) == 1
    assert pow(2, p, q+2) != 1
    return q


def expected_passes(residues, chosen, passed, available):
    """Spend each residue's quota uniformly among available candidates."""
    pool = np.bincount(residues[available], minlength=int(residues.max()) + 1)
    quota = np.bincount(residues[chosen], minlength=len(pool))
    clear = np.bincount(residues[passed], minlength=len(pool))
    assert np.all(quota <= pool) and not (passed & ~available).any()
    expectation = (quota * clear / np.maximum(1, pool)).sum()
    # Sum the pass fractions at each chosen position instead.
    groups = residues[chosen]
    assert abs((clear[groups] / pool[groups]).sum() - expectation) < 1e-8
    return expectation


def transfer(prize, hits, known):
    """Choose all exponents matching a known prime's flags and residue."""
    templates = [independent_signature(p) for p in known]
    assert len(set(templates)) == len(templates)
    panels = []
    supply = np.zeros(4 << len(OFFSETS), dtype=np.int64)
    observed = np.zeros_like(supply)
    first, last = RANGES[1]
    for low in range(first, last, MILLION):
        high = low + MILLION
        a, b = prize["p"].searchsorted([low, high])
        block, masks = checked_masks(prize, low, high)
        assert np.array_equal(prize[a:b], block)
        keep = block["k"] == 0
        p = block["p"][keep]
        k = hits[a:b][keep]
        signature = 4 * masks[keep] + p % 4
        chosen = np.isin(signature, templates)
        passed = k == 0
        supply += np.bincount(signature, minlength=len(supply))
        observed += np.bincount(signature[~passed], minlength=len(observed))
        all_slots = np.ones(len(p), dtype=bool)
        panels.append([
            chosen.sum(),
            (chosen & passed).sum(),
            expected_passes(p % 4, chosen, passed, all_slots),
            expected_passes(p % 4, chosen, passed, passed | (k > 64)),
            expected_passes(p % 4620, chosen, passed, all_slots),
        ])
    data = np.array(panels)
    totals = data.sum(axis=0)
    assert totals[0] == supply[templates].sum()
    assert totals[0] - totals[1] == observed[templates].sum()
    print("Largest report matches, rejected", supply[templates[-1]], observed[templates[-1]])
    print("Slots, selected passes, uniform, direct, finer uniform", totals)
    rng = np.random.default_rng(202612234321)
    draws = rng.multinomial(len(data), np.full(len(data), 1/len(data)), size=19_999) @ data
    ratios = draws[:, 1:2] / draws[:, 2:]
    print("Selected / control, 95% intervals", totals[1] / totals[2:],
          np.quantile(ratios, [.025, .975], axis=0))
    return observed


def collisions(prize, hits, known, observed):
    selected = hits > 32
    sites = prize[selected]
    multipliers = hits[selected]
    assert len(sites) == 277_374 and multipliers.max() <= 128
    patterns = signatures(prize)[selected]
    counts = np.bincount(patterns, minlength=4 << len(OFFSETS))
    assert np.array_equal(counts, observed)
    winning = set()
    matched = 0
    for p in known:
        pattern = independent_signature(p)
        winning.add(pattern)
        indices = np.flatnonzero(patterns == pattern)
        assert len(indices) == counts[pattern]
        if not len(indices):
            print("No match", p)
            continue
        matched += 1
        i = int(indices[0])
        x, k = int(sites["p"][i]), int(multipliers[i])
        assert x >= 333 * MILLION and independent_signature(x) == pattern
        q = verify_divisor(x, k)
        print("Report, pattern, matches, first p, digits, k, q",
              p, pattern, len(indices), x, digits(x), k, q)
    print("Reports, matched, distinct patterns, distinct composites",
          len(known), matched, len(winning), int(sum(counts[i] for i in winning)))
    example = 334_424_399
    print("Grid example", example, digits(example), verify_divisor(example, 25_500))


def main():
    if not __debug__:
        raise RuntimeError("Enable verification assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("stream")
    parser.add_argument("extension")
    args = parser.parse_args()
    data = records(args.stream)
    historical_end = data["p"].searchsorted(RANGES[1][0])
    historical, prize = data[:historical_end], data[historical_end:]
    rows = historical[(historical["k"] == 0) & (historical["p"] != CENTER)]
    p = rows["p"]
    known = [int(x) for x in REPORTS if RANGES[0][0] <= x < RANGES[0][1]]
    locations = p.searchsorted(known)
    assert len(known) == 20 and np.array_equal(p[locations], known)
    print("Eligible", len(p))
    ranking("Uniform", np.zeros(len(p), dtype=np.uint8), p, locations)
    for key in ("single", "double"):
        ranking(key, rows[key], p, locations)
    check_optimum()
    oracle("Count and residue", 4 * rows["single"] + p % 4, locations)
    patterns = signatures(rows)
    assert patterns[locations].tolist() == [independent_signature(x) for x in known]
    oracle("Flags and residue", patterns, locations)
    assert REPORTS[-1] == 136_279_841
    known.append(int(REPORTS[-1]))
    hits = extended_hits(prize, args.extension)
    observed = transfer(prize, hits, known)
    collisions(prize, hits, known, observed)


if __name__ == "__main__":
    main()
