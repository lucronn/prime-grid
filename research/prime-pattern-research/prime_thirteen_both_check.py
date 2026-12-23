"""Check the two-line match with direct archive membership and modular powers."""

from argparse import ArgumentParser
from fractions import Fraction
from math import gcd
from pathlib import Path

import numpy as np
from flint import fmpz

from mersenne import screened_probability
from prime_thirteen_coverage import ARCHIVE, REPORTS, read_snapshot
from prime_thirteen_coverage_replay import MILLION, extended_hits, records
from prime_thirteen_euler import digits
from prime_thirteen_first import verify_divisor

SHIFTS = [30_030 * i for i in range(-6, 7) if i]
MODULUS = 17 * 19 * 23 * 29 * 31 * 37 * 41 * 43
# Smaller odd primes divide every shift and cannot divide M_p here.
PERIOD = 27_720
# Public PrimeNet entries retrieved after the six nearest matches were fixed.
FACTORS = {
    370_042_601: [895_665_173_079_239],
    380_785_297: [207_214_219_780_273, 755_519_915_630_671],
    422_465_873: [18_810_396_921_929_759],
    430_981_393: [1_273_722_408_872_201, 209_035_608_901_096_337],
}


def value_bits(p):
    residue = pow(2, p, MODULUS) - 1
    return [gcd(residue + z, MODULUS) == 1 for z in SHIFTS]


def direct(p):
    return [bool(fmpz(p + z).is_prime()) for z in SHIFTS] + value_bits(p)


def bits(rows, m, table):
    """Index actual prime exponents in a local array, completing both outer edges."""
    low, high = m * MILLION, (m + 1) * MILLION
    start, stop = low + min(SHIFTS), high + max(SHIFTS)
    a, b, c, d = rows["p"].searchsorted([start, low, high, stop])
    prime = np.zeros(stop - start, dtype=bool)
    prime[rows["p"][a:d] - start] = True
    if m == 333:
        prime[:low-start] = [bool(fmpz(i).is_prime()) for i in range(start, low)]
    if m in (83, 449):
        prime[high-start:] = [bool(fmpz(i).is_prime()) for i in range(high, stop)]
    block = rows[b:c]
    p = block["p"].astype(int)
    line = np.column_stack([prime[p - start + z] for z in SHIFTS])
    assert np.array_equal(line.sum(axis=1), block["single"])
    return b, c, np.column_stack((line, table[p % PERIOD]))


def history(rows, table, models):
    total = Fraction()
    for residue in (1, 3):
        model = max(p for p in models if p % 4 == residue and p < 19 * MILLION)
        reports = [p for p in models if p % 4 == residue and 20 * MILLION <= p < 84 * MILLION]
        order = []
        for m in range(20, 84):
            a, b, flags = bits(rows, m, table)
            p = rows["p"][a:b]
            k = rows["k"][a:b]
            use = (p % 4 == residue) & ((k == 0) | (k > 16))
            x = p[use].astype(np.int64)
            errors = np.count_nonzero(flags[use] != models[model], axis=1)
            order.append(errors * 100 * MILLION + x)
            for j in np.flatnonzero(np.isin(x, reports)):
                before = int((errors < errors[j]).sum())
                size = int((errors == errors[j]).sum())
                share = Fraction(len(x) - 4 * before, 4 * size)
                total += min(1, max(0, share))
        ranking = np.sort(np.concatenate(order)) % (100 * MILLION)
        matched = np.flatnonzero(np.isin(ranking, reports))
        assert len(matched) == len(reports)
        print("Model, first, first report, rank", model, ranking[0], ranking[matched[0]], matched[0] + 1)
    print("Historical top-quarter reports", float(total))


def prize(rows, extension, table, models, inventory):
    # A low bit for p modulo four and a binary vector in the opposite order
    # from the first implementation's two packed masks.
    weights = 2 ** np.arange(24, 0, -1)
    keys = [int(flags @ weights) + (p % 4 == 3) for p, flags in models.items()]
    assert len(set(keys)) == 21
    model = max(models)
    nearby = []
    count = rejected = eligible = 0
    for m in range(333, 450):
        a, b, flags = bits(rows, m, table)
        keep = rows["k"][a:b] == 0
        p = rows["p"][a:b][keep]
        k = extension[a:b][keep]
        pixels = flags[keep]
        same = np.isin(pixels @ weights + (p % 4 == 3), keys)
        count += int(same.sum())
        for j in np.flatnonzero(same):
            x = int(p[j])
            assert np.array_equal(direct(x), pixels[j])
            if k[j]:
                q = 2 * int(k[j]) * x + 1
                assert pow(2, x, q) == 1 and pow(2, x, q + 2) != 1
                rejected += 1
        relevant = p % 4 == model % 4
        near = relevant & (np.count_nonzero(pixels != models[model], axis=1) <= 1)
        for j in np.flatnonzero(near):
            x = int(p[j])
            diffs = np.flatnonzero(models[model] != direct(x))
            assert len(diffs) <= 1
            pos = inventory.searchsorted(x)
            listed = pos < len(inventory) and inventory[pos] == x
            nearby.append((x, diffs.tolist(), int(k[j]), bool(listed)))
        eligible += int(relevant.sum())
    print("Exact matches, verified rejections", count, rejected)
    print("Same residue, near copies", eligible, len(nearby))
    print("Exponent, different sites, k, listed", nearby[:12])
    selected = [x for x, _, _, listed in nearby if listed]
    assert all(len(diffs) == 1 for _, diffs, _, _ in nearby)
    assert [x for x, _, _, listed in nearby if not listed] == sorted(FACTORS)
    assert selected == [437_086_193, 447_801_889]
    print("Listed ties", selected)
    for x, factors in FACTORS.items():
        for q in factors:
            k, remainder = divmod(q - 1, 2 * x)
            assert remainder == 0 and fmpz(q).is_prime() and verify_divisor(x, k) == q
    assert direct(380_785_297) == direct(430_981_393) == direct(447_801_889)
    for x in selected:
        print("Exponent, digits, generic denominator at TF76", x, digits(x), 1 / screened_probability(x, 76))


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("coverage", type=Path)
    parser.add_argument("--archive", type=Path, default=ARCHIVE)
    args = parser.parse_args()
    rows = records(args.coverage / "records.bin")
    split = rows["p"].searchsorted(333 * MILLION)
    table = np.array([value_bits(i) for i in range(PERIOD)])
    assert pow(2, PERIOD, MODULUS) == 1
    models = {int(p): np.array(direct(int(p))) for p in REPORTS if p > 500_000}
    history(rows[:split], table, models)
    _, inventory = read_snapshot(args.archive)
    extension = extended_hits(rows[split:], args.coverage / "more.bin")
    prize(rows[split:], extension, table, models, inventory)


if __name__ == "__main__":
    main()
