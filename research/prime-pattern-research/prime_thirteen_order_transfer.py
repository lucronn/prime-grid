"""Separate eligible prime Q exposure from the actual Mersenne order test."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path

import numpy as np

from prime_thirteen_coverage import top_quarter
from prime_thirteen_coverage_masks import FIRST, LAST, MASK_COUNT, checked_masks
from prime_thirteen_coverage_replay import MILLION, extended_hits, records


OPPORTUNITIES = "b7a6458cae95db705ffe92191fa10385f47d2e14ce07449727be8ccc5d2dd062"
HITS = "9fada4273dd54a3c6390d736d459a4834d6acf803efe74dcb1b838ed70e72202"
MASKS = "6829a98f916bf5bed9fa84edf2a0c4df26f242dabc6acdb73fea70fd5d718017"
K = np.arange(33, 129)
BANDS = (slice(0, 32), slice(32, 96))
RULES = ("trained", "density", "shuffled")


def read_bits(path, digest):
    masks = np.memmap(path, dtype=np.uint8, mode="r")
    assert masks.size == 12 * 5_107_068 and sha256(masks).hexdigest() == digest
    return masks.reshape(-1, 12)


def rank(values):
    _, levels = np.unique(values, return_inverse=True)
    return top_quarter(levels)


def observations(opportunities, hits, first, totals):
    """Use each exact k rate within this million and residue. Keep repeated hits."""
    eligible = np.unpackbits(opportunities, axis=1, bitorder="little")
    actual = np.unpackbits(hits, axis=1, bitorder="little")
    assert (actual <= eligible).all()
    assert np.array_equal(np.where(actual.any(axis=1), 33 + actual.argmax(axis=1), 0), first)
    n = eligible.sum(axis=0, dtype=np.int64)
    h = actual.sum(axis=0, dtype=np.int64)
    assert (n > 0).sum() == 48
    totals[0] += n
    totals[1] += h
    rate = np.divide(h, n, out=np.zeros(len(n)), where=n != 0)
    row, column = np.nonzero(eligible)
    at_risk = (first[row] == 0) | (K[column] <= first[row])
    totals[2] += np.bincount(column[at_risk], minlength=len(K))
    totals[3] += np.bincount(first, minlength=129)[33:]
    data = np.zeros((len(first), 4))
    for index, band in enumerate(BANDS):
        which = (column >= band.start) & (column < band.stop)
        data[:, 2*index] = actual[:, band].sum(axis=1)
        data[:, 2*index+1] = np.bincount(row[which], rate[column[which]], minlength=len(first))
    assert np.allclose(data.sum(axis=0), np.repeat([h[band].sum() for band in BANDS], 2),
                       rtol=0, atol=1e-7)
    return data


def collect(directory, output):
    archive = records(directory/"records.bin")
    block = archive[archive["p"].searchsorted(FIRST * MILLION):]
    first = extended_hits(block, directory/"more.bin")
    opportunities = read_bits(output/"opportunities.bin", OPPORTUNITIES)
    hits = read_bits(output/"hits.bin", HITS)
    rng = np.random.default_rng(20261223171)
    # Residue, actual/shuffled, observed/expected, pattern.
    train = np.zeros((2, 2, 2, MASK_COUNT))
    by_k = np.zeros((4, len(K)), dtype=np.int64)
    counts = np.zeros(3, dtype=np.int64)
    panels, controls = [], []
    digest = sha256()
    cursor = offset = 0
    for m in range(FIRST, LAST):
        raw, masks = checked_masks(block, m*MILLION, (m+1)*MILLION)
        digest.update(masks.astype("<u2").tobytes())
        keep = raw["k"] == 0
        outcome = first[offset:offset+len(raw)][keep]
        offset += len(raw)
        keys = masks[keep]
        suffix = raw["p"][keep] % 4
        span = slice(cursor, cursor+len(keys))
        cursor = span.stop
        counts[int(m >= 390) + int(m >= 391)] += len(keys)
        panel = np.zeros((len(RULES), 5))
        control = np.zeros(4)
        for r, residue in enumerate((1, 3)):
            group = suffix == residue
            key, k = keys[group], outcome[group]
            data = observations(opportunities[span][group], hits[span][group], k, by_k)
            if m < 390:
                for table, labels in zip(train[r], (key, rng.permutation(key)), strict=True):
                    for j in (0, 1):
                        table[j] += np.bincount(labels, data[:, j] + data[:, j+2], minlength=MASK_COUNT)
            elif m >= 391:
                trained, shuffled = (train[r, :, 0] + 8) / (train[r, :, 1] + 8)
                weights = np.array([rank(-trained[key]), top_quarter(np.bitwise_count(key)),
                                    rank(-shuffled[key])])
                panel[:, :4] += weights @ data
                passed = k == 0
                panel[:, 4] += weights @ passed
                deep = int(np.count_nonzero(passed | (k > 64)))
                quota = len(k) / 4
                assert deep >= quota
                control += [quota, data[:, ::2].sum()/4, passed.sum()/4, quota * passed.sum()/deep]
        if m >= 391:
            panels.append(panel)
            controls.append(control)
    assert offset == len(block) and cursor == len(hits)
    assert digest.hexdigest() == MASKS
    print("Training, gap, evaluation", counts)
    return by_k, np.asarray(panels), np.asarray(controls)


def calibration(totals, detail):
    for name, (eligible, hits) in zip(("full", "first"), totals.reshape(2, 2, -1), strict=True):
        assert np.array_equal(eligible > 0, K % 4 != 2)
        expected = eligible / K
        for band in (*BANDS, slice(None)):
            h, e = hits[band].sum(), expected[band].sum()
            print(name, K[band][0], K[band][-1], "eligible, hits, expected, ratio",
                  eligible[band].sum(), h, e, h/e)
        if detail:
            for k, n, h, e in zip(K, eligible, hits, expected, strict=True):
                print(name, "k, eligible, hits, expected", k, n, h, e)
        # Descriptive standardized deviations only. The same p may occur at several k.
        active = eligible > 0
        z = (hits[active]-expected[active]) / np.sqrt(expected[active]*(1-1/K[active]))
        j = np.argmax(np.abs(z))
        print(name, "largest absolute standardized deviation at k, signed value",
              K[active][j], z[j])


def summaries(panel, control):
    assert panel.shape == (59, 3, 5) and control.shape == (59, 4)
    # Resample neighboring groups together. All policies use the same draw.
    rng = np.random.default_rng(20261223172)
    starts = np.arange(0, len(panel), 3)
    draws = rng.multinomial(len(starts), np.full(len(starts), 1/len(starts)), size=19_999)
    blocks = np.add.reduceat(control, starts, axis=0)
    quota, uniform_hits, uniform_pass, direct_pass = control.sum(axis=0)
    print("Quota, uniform hits, uniform passes, direct passes", quota, uniform_hits, uniform_pass, direct_pass)
    _, h, u, d = (draws @ blocks).T
    for key, rows in zip(RULES, panel.transpose(1, 0, 2), strict=True):
        first_hits, first_expected, later_hits, later_expected, passed = rows.sum(axis=0)
        hits, expected = first_hits + later_hits, first_expected + later_expected
        print(key, "first and later actual/expected, total, passes",
              first_hits, first_expected, later_hits, later_expected, hits, expected, passed)
        print(key, "ratios by band", first_hits/first_expected, later_hits/later_expected)
        x, y, z, w, p = (draws @ np.add.reduceat(rows, starts, axis=0)).T
        for measure, point, sample in (
            ("order", hits/expected, (x+z)/(y+w)),
            ("exposure", expected/uniform_hits, (y+w)/h),
            ("all hits", hits/uniform_hits, (x+z)/h),
            ("pass over uniform", passed/uniform_pass, p/u),
            ("pass over direct", passed/direct_pass, p/d),
        ):
            print(key, measure, point, "97.5% interval", np.quantile(sample, [0.0125, 0.9875]))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable order and mask checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("coverage", type=Path)
    parser.add_argument("results", type=Path)
    parser.add_argument("--detail", action="store_true")
    args = parser.parse_args()
    totals, panel, control = collect(args.coverage, args.results)
    calibration(totals, args.detail)
    summaries(panel, control)
