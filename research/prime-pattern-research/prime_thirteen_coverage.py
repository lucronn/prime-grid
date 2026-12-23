"""Measure the 13-row policy on all covered blocks and the archived prize queue."""
from argparse import ArgumentParser
from bisect import bisect_left
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import accumulate
from math import ceil, lcm, prod
from pathlib import Path
from time import process_time
import gzip
import json
import re

import numpy as np
from sympy.ntheory.primetest import MERSENNE_PRIME_EXPONENTS

from prime_thirteen_coverage_replay import MILLION, records
from prime_thirteen_exponents import segment


ARCHIVE = (Path(__file__).resolve().parent.parent / "experiments/short-transform-332268407/race/common-power/folded-lucas/grid_census_20261219")
MANIFEST = "5b712c82d767cb4e8078c3b93b58f91975feba77294a00febfbbbee609ae1396"
INVENTORY = "6d3584f0e5adedec08ca25e05ea7242ab0141c9549325e6f58b749ba72dda358"
RULES = ("uniform", "D", "2D", "through32")
REPORTS = sorted(MERSENNE_PRIME_EXPONENTS)


def read_snapshot(root):
    manifest = (root / "manifest.json").read_bytes()
    assert sha256(manifest).hexdigest() == MANIFEST
    files = json.loads(manifest)

    def read(name):
        raw = gzip.decompress((root / (name + ".gz")).read_bytes())
        assert sha256(raw).hexdigest() == files[name]["sha256"]
        return raw.decode()

    page = read("primenet").split('id="report1"', 1)[1].split("</table>", 1)[0]
    assert 'title="Unfactored and no PRP/LL tests"' in page
    status = []
    for line in re.findall(r"<tr[^>]*>(.*?)</tr>", page, re.S):
        cells = re.findall(r"<td[^>]*>(.*?)</td>", line, re.S)
        if len(cells) == 1 and 'colspan="16"' in line:
            continue
        if cells:
            row = [int(re.sub("<[^>]*>", "", cell).strip() or 0) for cell in cells]
            assert len(row) == 16 and row[0] == len(status) * MILLION
            assert sum(row[2:8]) == row[1]
            status.append(row)
    table = np.array(status)
    assert table.shape == (1000, 16)
    assert np.array_equal(table[:, 2], np.bincount(np.array(REPORTS) // MILLION, minlength=1000))
    assert not table[:84, 5:8].any() and table[84, 5:8].sum() > 0

    pieces = []
    for name in ["short.csv", "tf77.csv", *sorted(k for k in files if k.startswith("rows"))]:
        url = files[name]["url"]
        assert "assigned=-1&ll=-1&prp=-1" in url
        text = read(name).split("Query results limited", 1)[0].strip()
        lines = text.splitlines()
        assert lines[0] == "Exponent,TF,P-1 B1,P-1 B2,ECM Tlevel,LL status,PRP status"
        assert all(row.endswith(",,") for row in lines[1:])
        values = np.fromiter((int(row.split(",", 1)[0]) for row in lines[1:]), dtype="<u4")
        assert (values[1:] > values[:-1]).all()
        pieces.append(values)
    # The short range overlaps the upper-depth report. The first two
    # low-depth pages also share the exponent at the page boundary.
    inventory = np.unique(np.concatenate(pieces))
    assert sha256(inventory).hexdigest() == INVENTORY
    return table, inventory[inventory >= 333 * MILLION]


def top_quarter(scores):
    """Uniform ties at the score where the top quarter ends."""
    counts = np.bincount(scores)
    above = len(scores) - np.cumsum(counts)
    fraction = np.clip((len(scores) / 4 - above) / np.maximum(1, counts), 0, 1)
    weights = fraction[scores]
    assert abs(weights.sum() - len(scores) / 4) < 1e-8
    return weights


def quarter_law(scores, target):
    """Get the exact law of the tie-averaged hit for a uniform report location."""
    ordered = np.sort(scores)[::-1]
    boundary = ordered[(len(scores) - 1) // 4]
    high = int((ordered > boundary).sum())
    equal = int((ordered == boundary).sum())
    fraction = Fraction(len(scores) - 4 * high, 4 * equal)
    law = Counter({Fraction(0): len(scores) - high - equal, Fraction(1): high})
    law[fraction] += equal
    observed = fraction if target == boundary else Fraction(int(target > boundary))
    assert sum(share * count for share, count in law.items()) == Fraction(len(scores), 4)
    return observed, law


def exact_upper_tail(laws):
    # Only three possible values per stratum. Split the convolution
    # in halves and add integer multiplicities over the upper tail.
    unit = lcm(*(share.denominator for _, law in laws for share in law))
    cutoff = int(unit * sum(observed for observed, _ in laws))

    def partial(items):
        result = Counter({0: 1})
        for _, law in items:
            updated = Counter()
            for share, count in law.items():
                increment = int(unit * share)
                for value, ways in result.items():
                    updated[value + increment] += count * ways
            result = updated
        return result

    middle = len(laws) // 2
    left = partial(laws[:middle])
    right = partial(laws[middle:])
    values = sorted(right)
    prefix = list(accumulate((right[v] for v in values), initial=0))
    upper = sum(ways * (prefix[-1] - prefix[bisect_left(values, cutoff - value)])
                for value, ways in left.items())
    total = prod(sum(law.values()) for _, law in laws)
    assert sum(left.values()) * prefix[-1] == total
    return Fraction(upper, total)


def oracle(groups):
    # At most one report per stratum. The smallest known winning cell
    # gives the largest rate per guess, with no repeats among guesses.
    for name, sizes in zip(("D", "D+2D"), zip(*groups, strict=True)):
        smallest = min(sizes)
        print("Oracle, group sizes", name, sizes)
        print("Max chance in 14 and minimum tests for half", min(1, 14 / smallest), ceil(smallest / 2))


def summarize(totals, seed, rules=RULES):
    # Within each million, both residue classes travel together.
    # Bootstrap multiplicities avoid materializing a large table of repeated rows.
    n = len(totals)
    rng = np.random.default_rng(seed)
    resamples = rng.multinomial(n, np.full(n, 1 / n), size=19_999)
    hits, costs = totals.sum(axis=0).T
    boot_hits = resamples @ totals[:, :, 0]
    boot_costs = resamples @ totals[:, :, 1]
    assert np.all(boot_hits[:, 0] > 0)
    lift = hits / costs / (hits[0] / costs[0])
    samples = (boot_hits / boot_costs) / (boot_hits[:, :1] / boot_costs[:, :1])
    print("Rule, hits, relative work, yield per work, bootstrap interval")
    for i, name in enumerate(rules):
        print(name, hits[i], costs[i] / costs[0], lift[i], np.quantile(samples[:, i], [.025, .975]))
    return hits


def study(rows, table, targets, historical):
    start = process_time()
    groups, laws = [], []
    empty_slots = 0
    shuffled = np.zeros(99_999)
    shuffle = np.random.default_rng(202612232101)
    passed, deeper = 0, 0
    totals = []
    differences = []
    bands = range(0, 84) if historical else range(333, 450)
    for m in bands:
        left, right = rows["p"].searchsorted([m * MILLION, (m + 1) * MILLION])
        block = rows[left:right]
        missing = int(segment(2, 500_000).sum()) if m == 0 else 0
        assert len(block) + missing == table[m, 1]
        a, b = targets.searchsorted([m * MILLION, (m + 1) * MILLION])
        labels = targets[a:b]
        if historical:
            assert len(labels) == table[m, 2] - (sum(p < 500_000 for p in REPORTS) if m == 0 else 0)
        else:
            differences.append(table[m, 7] - len(labels))
        keep = block[(block["k"] == 0) | (block["k"] > 16)]
        passed += len(keep)
        deeper += np.count_nonzero(keep["k"] == 0)
        marked = np.zeros(len(keep), dtype=bool)
        indices = keep["p"].searchsorted(labels)
        assert np.array_equal(keep["p"][indices], labels) and not keep["k"][indices].any()
        marked[indices] = True
        sums = np.zeros((len(RULES), 2))
        for residue in (1, 3):
            match = keep["p"] % 4 == residue
            part = keep[match]
            target = marked[match]
            x = part["p"].astype(float)
            work = (x / MILLION)**2 * np.log2(x)
            single, double = part["single"], part["double"]
            policies = [np.full(len(x), .25), top_quarter(single),
                        top_quarter(double), top_quarter((part["k"] == 0).astype(int))]
            for i, weights in enumerate(policies):
                sums[i, 0] += weights[target].sum()
                sums[i, 1] += weights @ work
            if historical and not target.any():
                empty_slots += len(part) / 4
            if historical and target.any():
                assert target.sum() == 1
                laws.append(quarter_law(single, single[target][0]))
                same = single == single[target][0]
                both = same & (double == double[target][0])
                groups.append((int(same.sum()), int(both.sum())))
                shuffled += shuffle.choice(policies[1], size=len(shuffled), replace=True)
        totals.append(sums)
    print("Historical, raw, survived 16, survived 32, slots, total labels",
          historical, len(rows), passed, deeper, passed / 4, len(targets))
    hits = summarize(np.array(totals), 202612232102 if historical else 202612232103)
    assert hits[0] == len(targets) / 4
    if historical:
        print("Uniform-label upper tail for D, missed", (1 + (shuffled >= hits[1] - 1e-10).sum()) / 100_000,
              len(targets) - hits[1])
        assert abs(float(sum(v for v, _ in laws)) - hits[1]) < 1e-10
        print("Empty strata and slots", 2 * len(bands) - len(groups), empty_slots)
        print("Exact upper tail", float(exact_upper_tail(laws)))
        oracle(groups)
    else:
        extra = sum(differences)
        print("Untested outside the inventory, range per million", extra, min(differences), max(differences))
        assert min(differences) >= 0
        print("Nested sensitivity for D", 4 * hits[1] / (len(targets) + extra),
              4 * (hits[1] + extra) / (len(targets) + extra))
    print("Analysis CPU seconds", process_time() - start)


def main():
    if not __debug__:
        raise RuntimeError("Enable checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("stream", type=Path)
    parser.add_argument("--archive", default=ARCHIVE, type=Path)
    args = parser.parse_args()
    rows = records(args.stream)
    table, inventory = read_snapshot(args.archive)
    split = rows["p"].searchsorted(333 * MILLION)
    historical = np.array([p for p in REPORTS if 500_000 <= p < 84 * MILLION])
    assert len(historical) == 20
    study(rows[:split], table, historical, True)
    study(rows[split:], table, inventory, False)


if __name__ == "__main__":
    main()
