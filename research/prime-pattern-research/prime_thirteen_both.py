"""Predict from matching two lines around a prime exponent and its Mersenne value."""

from argparse import ArgumentParser
from math import lcm
from pathlib import Path

import numpy as np

from prime_thirteen_coverage import (
    ARCHIVE, REPORTS, exact_upper_tail, quarter_law, read_snapshot, summarize, top_quarter,
)
from prime_thirteen_coverage_replay import MILLION, RANGES, extended_hits, records
from prime_thirteen_first import (
    digits, expected_passes, independent_signature, signatures, verify_divisor,
)
from prime_thirteen_mersenne_partial import OFFSETS, PERIOD, PRIMES, mask_table


RULES = ("Uniform", "Both lines", "Exponent only", "Value only", "Direct to 32")
KNOWN = [int(p) for p in REPORTS if p >= RANGES[0][0]]


def value_mask(p):
    """Compute all the shifts directly at each prime without reducing the exponent."""
    residues = [(q, pow(2, p, q) - 1) for q in PRIMES]
    return sum(1 << i for i, z in enumerate(OFFSETS)
               if all((n + z) % q for q, n in residues))


def matching_scores(exponent, value, template):
    # The two low bits of the exponent signature hold its residue mod four.
    target = independent_signature(template)
    assert np.all(exponent % 4 == template % 4)
    first = 12 - np.bitwise_count(exponent ^ target)
    second = 12 - np.bitwise_count(value ^ value_mask(template))
    return first, second


def shuffled_tail(laws):
    """Shuffle one report per winning group with exact arithmetic at ties."""
    rng = np.random.default_rng(2026122362)
    scale = lcm(*(x.denominator for _, law in laws for x in law))
    sums = np.zeros(19_999, dtype=object)
    for _, law in laws:
        counts = np.cumsum(list(law.values()))
        selected = counts.searchsorted(rng.integers(counts[-1], size=len(sums)), side="right")
        sums += np.array([int(x * scale) for x in law], dtype=object)[selected]
    cutoff = int(scale * sum(hit for hit, _ in laws))
    print("Shuffles at or above observed", (sums >= cutoff).sum(), "of", len(sums))


def history(data, table):
    training = [p for p in KNOWN if p < 19 * MILLION]
    reports = [p for p in KNOWN if 20 * MILLION <= p < 84 * MILLION]
    assert len(training) == 8 and len(reports) == 12
    rows = data[(data["p"] >= 20 * MILLION) & ((data["k"] == 0) | (data["k"] > 16))]
    assert len(rows) == 3_165_379 and rows["p"][-1] < 84 * MILLION
    exponent = signatures(rows)
    totals = np.zeros((64, len(RULES), 2))
    laws = []
    for residue in (1, 3):
        template = max(p for p in training if p % 4 == residue)
        take = rows["p"] % 4 == residue
        p = rows["p"][take]
        first, second = matching_scores(exponent[take], table[p % PERIOD], template)
        combined = first + second
        direct = (rows["k"][take] == 0).astype(int)
        targets = [x for x in reports if x % 4 == residue]
        indices = p.searchsorted(targets)
        assert np.array_equal(p[indices], targets) and direct[indices].all()
        assert exponent[take][indices].tolist() == [independent_signature(x) for x in targets]
        winners = np.zeros(len(p), dtype=bool)
        winners[indices] = True
        best = max(combined[indices])
        earliest = indices[combined[indices] == best][0]
        above = int((combined > best).sum())
        ties = int((combined == best).sum())
        rank = above + int((combined[:earliest + 1] == best).sum())
        print("Template, pool, first choice", template, len(p), p[combined.argmax()])
        print("First report, score, above, tied, rank", p[earliest], best, above, ties, rank)
        for m in range(20, 84):
            a, b = p.searchsorted([m * MILLION, (m + 1) * MILLION])
            values = p[a:b].astype(float)
            work = (values / MILLION) ** 2 * np.log2(values)
            hit = winners[a:b]
            scores = (combined[a:b], first[a:b], second[a:b], direct[a:b])
            choices = [np.full(len(hit), 0.25), *map(top_quarter, scores)]
            for j, weights in enumerate(choices):
                totals[m - 20, j] += weights[hit].sum(), weights @ work
            if hit.any():
                assert hit.sum() == 1
                laws.append(quarter_law(scores[0], scores[0][hit].item()))
    hits = summarize(totals, 2026122361, RULES)
    assert len(laws) == 12 and abs(float(sum(x for x, _ in laws)) - hits[1]) < 1e-9
    print("Exact uniform upper tail", float(exact_upper_tail(laws)))
    shuffled_tail(laws)


def prize(data, extension, table, inventory):
    targets = {independent_signature(p): p for p in KNOWN}
    assert len(targets) == len(KNOWN) == 21
    expected = np.full(4 << len(OFFSETS), -1)
    for index, report in targets.items():
        expected[index] = value_mask(report)
    panels = []
    nominations = []
    counts = np.zeros((len(expected), 2), dtype=int)
    failures = []
    template = max(KNOWN)
    for m in range(333, 450):
        a, b = data["p"].searchsorted([m * MILLION, (m + 1) * MILLION])
        keep = data["k"][a:b] == 0
        rows = data[a:b][keep]
        k = extension[a:b][keep]
        p = rows["p"]
        exponent = signatures(rows)
        value = table[p % PERIOD]
        source = expected[exponent]
        exponent_only = source >= 0
        chosen = source == value
        passed = k == 0
        np.add.at(counts[:, 0], exponent[chosen], 1)
        np.add.at(counts[:, 1], exponent[chosen & ~passed], 1)
        for i in np.flatnonzero(chosen & ~passed):
            x = int(p[i])
            assert independent_signature(x) == exponent[i] and value_mask(x) == value[i]
            q = verify_divisor(x, int(k[i]))
            failures.append((targets[exponent[i]], x, digits(x), int(k[i]), q))

        all_rows = np.ones(len(p), dtype=bool)
        panels.append([
            len(p), exponent_only.sum(), chosen.sum(), (chosen & passed).sum(),
            expected_passes(p % 4, chosen, passed, all_rows),
            expected_passes(p % 4, chosen, passed & exponent_only, exponent_only),
            expected_passes(p % 4, chosen, passed, passed | (k > 64)),
            expected_passes(p % 4620, chosen, passed, all_rows),
            expected_passes(p % PERIOD, chosen, passed, all_rows),
            expected_passes(exponent, chosen, passed & exponent_only, exponent_only),
        ])

        c, d = inventory.searchsorted([m * MILLION, (m + 1) * MILLION])
        available = inventory[c:d]
        ix = p.searchsorted(available)
        assert np.array_equal(p[ix], available) and passed[ix].all()
        ix = ix[p[ix] % 4 == template % 4]
        first, second = matching_scores(exponent[ix], value[ix], template)
        score = first + second
        top = int(score.argmax())
        nominations.append((int(score[top]), int(p[ix[top]]), int(first[top]),
                            int(second[top]), int((score == score[top]).sum()), len(ix)))
    totals = np.array(panels).sum(axis=0)
    assert tuple(totals[:2]) == (5_107_068, 39_866)
    assert counts[:, 0].sum() == totals[2] and counts[:, 1].sum() == len(failures)
    assert len(failures) == totals[2] - totals[3]
    for index, report in targets.items():
        print("Report, matches, verified exclusions", report, *counts[index])
    print("First exclusion (report, exponent, digits, k, q)", failures[:1])
    print("Starting pool, exponent matches, joint matches, passes, controls", totals)
    rng = np.random.default_rng(2026122363)
    draws = rng.multinomial(len(panels), np.full(len(panels), 1/len(panels)), size=19_999)
    samples = draws @ np.array(panels)[:, 3:]
    assert np.all(samples[:, 1:] > 0)
    print("Pass ratios", totals[3] / totals[4:])
    print("95% intervals", np.quantile(samples[:, :1] / samples[:, 1:], [.025, .975], axis=0))
    score, x, first, second, _, _ = min(nominations, key=lambda row: (-row[0], row[1]))
    assert x % 4 == template % 4
    assert first == 12 - (independent_signature(x) ^ independent_signature(template)).bit_count()
    assert second == 12 - (value_mask(x) ^ value_mask(template)).bit_count()
    print("Eligible, tied", sum(row[5] for row in nominations),
          sum(row[4] for row in nominations if row[0] == score))
    print("Template, nomination, digits, scores", template, x, digits(x), first, second)
    for n in (template, x):
        print("Exponent, masks low bit first", n, format(independent_signature(n) >> 2, "012b")[::-1],
              format(value_mask(n), "012b")[::-1])


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions for data verification")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("coverage", type=Path)
    parser.add_argument("--archive", type=Path, default=ARCHIVE)
    args = parser.parse_args()
    data = records(args.coverage / "records.bin")
    split = data["p"].searchsorted(RANGES[1][0])
    table = mask_table()
    assert all(table[p % PERIOD] == value_mask(p) for p in KNOWN)
    history(data[:split], table)
    extension = extended_hits(data[split:], args.coverage / "more.bin")
    _, available = read_snapshot(args.archive)
    inventory = available[available < RANGES[1][1]]
    assert len(inventory) == 2_315_952
    prize(data[split:], extension, table, inventory)


if __name__ == "__main__":
    main()
