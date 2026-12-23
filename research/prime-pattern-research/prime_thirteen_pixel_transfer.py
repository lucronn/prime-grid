"""Compare full squares to the neighborhoods of earlier reported discoveries."""
from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

from flint import fmpz
import numpy as np

from prime_thirteen_coverage import REPORTS, exact_upper_tail, quarter_law, summarize, top_quarter
from prime_thirteen_exponents import segment
from prime_thirteen_pixel_forecast import GRID, MARKS, MILLION, PIXEL_DIGEST, records


OFFSETS = sorted(z for z in GRID if z and z % 2 == 0)
RULES = ("uniform", "earlier discoveries", "original", "column", "through32")


def surrounding(p):
    return {z for z in GRID if z and fmpz(int(p) + z).is_prime()}


def fraction_table():
    """Ranks preserve equality between unreduced fractions such as 1/2 and 4/8."""
    size = len(OFFSETS)
    values = sorted({Fraction(n, d) for d in range(1, size + 1) for n in range(d + 1)})
    table = np.full((size + 1, size + 1), -1, dtype=np.int16)
    for index, value in enumerate(values):
        for multiple in range(1, 1 + size // value.denominator):
            table[multiple * value.numerator, multiple * value.denominator] = index
    assert all(values[table[n, d]] == Fraction(n, d)
               for d in range(1, size + 1) for n in range(d + 1))
    return table, values


def block_scores(x, old, templates, table):
    margin = max(OFFSETS)
    start = int(x[0]) - margin
    flags = segment(start, int(x[-1]) + margin + 1)
    center = x.astype(np.int64) - start
    sites = np.array([flags[center + z] for z in OFFSETS])
    assert np.array_equal(sites.sum(axis=0), old[:, 1])
    assert np.array_equal(sites[np.isin(OFFSETS, MARKS)].sum(axis=0), old[:, 0])
    best = np.zeros(len(x), dtype=np.int16)
    for template in templates:
        shared = sites[np.isin(OFFSETS, list(template))].sum(axis=0, dtype=np.uint8)
        union = old[:, 1] + len(template) - shared
        rank = table[shared, union]
        assert (rank >= 0).all()
        np.maximum(best, rank, out=best)
    return best


def main():
    if not __debug__:
        raise RuntimeError("Enable checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("stream", type=Path)
    parser.add_argument("pixels", type=Path)
    args = parser.parse_args()
    rows = records(args.stream)
    old = np.memmap(args.pixels, mode="r", dtype=np.uint8).reshape(len(rows), 2)
    assert sha256(old).hexdigest() == PIXEL_DIGEST
    training = [p for p in REPORTS if 500_000 <= p < 19 * MILLION]
    reports = [p for p in REPORTS if 20 * MILLION <= p < 84 * MILLION]
    assert len(training) == 8 and len(reports) == 12
    templates = [surrounding(p) for p in training]
    for p, marks in zip(training, templates, strict=True):
        idx = rows["p"].searchsorted(p)
        assert all(z in OFFSETS for z in marks)
        assert old[idx].tolist() == [len(marks.intersection(MARKS)), len(marks)]
    print("Templates with neighbor counts", list(zip(training, map(len, templates))))
    table, values = fraction_table()
    counts = np.zeros(len(values), dtype=np.int64)
    totals, laws, best_reports = [], [], []
    for m in range(20, 84):
        a, b = rows["p"].searchsorted([m * MILLION, (m + 1) * MILLION])
        first_hit = rows["k"][a:b]
        keep = a + np.flatnonzero((first_hit == 0) | (first_hit > 16))
        block = rows[keep]
        x = block["p"]
        pixels = old[keep]
        scores = block_scores(x, pixels, templates, table)
        counts += np.bincount(scores, minlength=len(counts))
        target = np.isin(x, reports)
        for i in np.flatnonzero(target):
            actual = surrounding(x[i])
            reference = max(Fraction(len(actual & t), len(actual | t)) for t in templates)
            assert reference == values[scores[i]]
            best_reports.append((int(scores[i]), int(x[i])))
        totals_m = np.zeros((len(RULES), 2))
        for r in (1, 3):
            match = x % 4 == r
            size = x[match].astype(float)
            work = (size / MILLION) ** 2 * np.log2(size)
            winners = target[match]
            if winners.any():
                assert winners.sum() == 1
                laws.append(quarter_law(scores[match], scores[match][winners][0]))
            rankings = [scores[match], pixels[match, 0], block["single"][match],
                        (block["k"][match] == 0).astype(int)]
            choices = [np.full(len(size), .25)] + [top_quarter(s) for s in rankings]
            for j, weights in enumerate(choices):
                totals_m[j, 0] += weights[winners].sum()
                totals_m[j, 1] += weights @ work
        totals.append(totals_m)
    assert len(laws) == len(reports)
    hits = summarize(np.array(totals), 202612231903, RULES)
    assert abs(hits[1] - float(sum(h for h, _ in laws))) < 1e-10
    print("Exact upper tail", float(exact_upper_tail(laws)))
    top = int(np.flatnonzero(counts)[-1])
    best, p = max(best_reports)
    print("Pool, best similarity, tied", counts.sum(), values[top], counts[top])
    print("Best report, score, strictly ahead, tied", p, values[best], counts[best + 1:].sum(), counts[best])


if __name__ == "__main__":
    main()

