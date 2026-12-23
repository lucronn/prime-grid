"""First-rank bounds for any increasing combination of the four grid counts."""
from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from math import comb
from pathlib import Path

from flint import fmpz_poly
import numpy as np

from mersenne import chance, screened_probability
from prime_thirteen_coverage import REPORTS
from prime_thirteen_coverage_replay import MILLION, RANGES, extended_hits, records
from prime_thirteen_directions import STEP
from prime_thirteen_euler import checked_prime, digits
from prime_thirteen_first import expected_passes, success, verify_divisor
from prime_thirteen_pixel_forecast import CENTER, GRID, MARKS, PIXEL_DIGEST


# Public PrimeNet exponent reports, December 23, 2026, after locking the cuts.
TF_BITS = {
    334_115_863: 77,
    339_775_153: 77,
    342_930_229: 76,
    364_810_003: 76,
    385_102_303: 76,
    405_281_713: 76,
    407_264_323: 76,
    437_391_043: 76,
    446_502_313: 76,
}
PUBLIC_DIVISORS = {
    334_175_923: 110_278_054_591,
    354_521_353: 4_070_639_700_683_417,
    376_785_553: 1_979_631_295_463,
    409_925_143: 68_159_073_376_897,
    416_113_933: 1_437_257_524_583,
    447_597_463: 351_811_605_919,
}


def coordinates(p):
    """Direct primality checks, independent of the two score streams."""
    assert checked_prime(p)
    neighbors = {z for z in GRID if z and checked_prime(p + z)}
    marked = neighbors.intersection(MARKS)
    column = sum(GRID[z][1] == 0 for z in marked)
    double = sum(checked_prime(p + i * 2 * STEP) for i in range(-6, 7) if i)
    return column, len(marked) - column, double, len(neighbors) - len(marked)


def features(rows, pixels):
    column = rows["single"]
    overlap, density = pixels.T
    assert np.all(column <= overlap) and np.all(overlap <= density)
    return column, overlap - column, rows["double"], density - overlap


def histogram(columns):
    # Reserve the final bin on each axis for a strict query above its maximum.
    shape = tuple(int(c.max()) + 2 for c in columns)
    cells = np.ravel_multi_index(columns, shape)
    counts = np.bincount(cells, minlength=int(np.prod(shape))).reshape(shape)
    upper = counts
    for axis in range(len(columns)):
        upper = np.flip(np.cumsum(np.flip(upper, axis), axis=axis), axis)
    assert upper.flat[0] == len(cells)
    return counts, upper


def ceiling(sizes, budget):
    """Bound the first group containing any win by its possible win counts."""
    assert 0 < budget <= min(sizes)
    return max(success(n, h, budget) for h, n in enumerate(sorted(sizes), start=1))


def bounds(columns, targets):
    counts, upper = histogram(columns)
    inclusive = []
    forced, strict = [], []
    thresholds = []
    points = [point[:len(columns)] for point in targets.values()]
    for p, point in targets.items():
        x = point[:len(columns)]
        tied = int(counts[x])
        total = int(upper[x])
        greater = int(upper[tuple(v+1 for v in x)])
        assert 0 <= greater <= total - tied and tied > 0
        forced.append((total - tied, p, tied))
        strict.append((greater, p))
        inclusive.append(total)
        wins = sum(all(a >= b for a, b in zip(other, x, strict=True)) for other in points)
        thresholds.append((total, wins, x))
        print("Report", p, x, "ahead, equal, higher on all", total - tied, tied, greater)
    print("Best (ahead, p, same vector)", min(forced), "minimum higher on all", min(strict))
    for budget in (1, 14):
        limit = ceiling(inclusive, budget)
        best, n, h, threshold = max((success(n, h, budget), n, h, x) for n, h, x in thresholds)
        assert best == limit <= sum(Fraction(budget, n) for n in inclusive)
        print("Sharp uniform tie result", budget, float(best), "threshold, size, wins", threshold, n, h)
    return upper


def historical_tail(exponents, columns, upper, targets):
    """Allow the threshold to follow any of the twenty historical discoveries."""
    assert min(upper[x] for x in targets.values()) == 377
    strata = {(p // MILLION, p % 4) for p in targets}
    assert len(strata) == len(targets)
    miss = Fraction(1)
    for block, residue in strata:
        a, b = exponents.searchsorted([block*MILLION, (block+1)*MILLION])
        selected = exponents[a:b] % 4 == residue
        sizes = upper[tuple(c[a:b][selected] for c in columns)]
        miss *= Fraction(int(np.count_nonzero(sizes > 377)), len(sizes))
    print("Historical upper-set size tail", float(1 - miss))


def nominations(candidates):
    """Check the archived and public witnesses without generating a large power."""
    assert {p for p, k, point in candidates if k == 0} == TF_BITS.keys() | PUBLIC_DIVISORS.keys()
    assert not TF_BITS.keys() & PUBLIC_DIVISORS.keys()
    rates = []
    for p, k, point in candidates:
        assert coordinates(p) == point
        if p in TF_BITS:
            rate = screened_probability(p, TF_BITS[p])
            rates.append(rate)
            print("Untested", p, digits(p), point, TF_BITS[p], "bits, one in", 1/rate)
        else:
            q = 2*k*p + 1 if k else PUBLIC_DIVISORS[p]
            multiplier, remainder = divmod(q-1, 2*p)
            assert not remainder and verify_divisor(p, multiplier) == q
            assert k or multiplier > 128
            print("Composite", p, digits(p), point, "divisor", q)
    print("Generic model, number open, sum, independent chance, one in",
          len(rates), sum(rates), chance(rates), 1/chance(rates))


def transfer(rows, pixels, hits):
    """Apply the fixed four cutoffs to the previously screened prize stream."""
    law = fmpz_poly([1])
    total = 1
    candidates = []
    slots = kept = population = 0
    uniform = direct = 0.0
    for low in range(*RANGES[1], MILLION):
        a, b = rows["p"].searchsorted([low, low+MILLION])
        eligible = rows["k"][a:b] == 0
        block = rows[a:b][eligible]
        column, side, double, blank = features(block, pixels[a:b][eligible])
        chosen = (column >= 5) & (side >= 9) & (double >= 6) & (blank >= 11)
        k = hits[a:b][eligible]
        for i in np.flatnonzero(chosen):
            point = tuple(int(c[i]) for c in (column, side, double, blank))
            candidates.append((int(block["p"][i]), int(k[i]), point))
        passed = k == 0
        population += len(block)
        slots += int(chosen.sum())
        kept += int((chosen & passed).sum())
        residues = block["p"] % 4
        uniform += expected_passes(residues, chosen, passed, np.ones_like(chosen))
        direct += expected_passes(residues, chosen, passed, passed | (k > 64))
        for residue in (1, 3):
            group = residues == residue
            n, h, quota = int(group.sum()), int((group & passed).sum()), int((group & chosen).sum())
            law *= fmpz_poly([comb(h, j) * comb(n-h, quota-j) for j in range(quota+1)])
            total *= comb(n, quota)
    coeffs = [int(c) for c in law.coeffs()]
    assert population == 5_107_068 and sum(coeffs) == total
    assert abs(sum(i*c for i, c in enumerate(coeffs))/total - uniform) < 1e-8
    print("Prize slots, passes, uniform, direct, upper tail",
          slots, kept, uniform, direct, sum(coeffs[kept:])/total)
    assert len(candidates) == slots == 17
    nominations(candidates)


def check_small():
    """Exhaust weak score orders on the Boolean square, with one duplicated input."""
    square = list(product(range(2), repeat=2))
    edges = [(0, 1), (0, 2), (1, 3), (2, 3)]
    checks = 0
    for repeat in range(4):
        points = square + [square[repeat]]
        counts, upper = histogram(tuple(np.array(values) for values in zip(*points)))
        best = [len(points)] * len(points)
        pairs = list(combinations(range(len(points)), 2))
        limits = {}
        for pair in pairs:
            sizes = [int(upper[points[i]]) for i in pair]
            for budget in range(1, min(sizes)+1):
                limits[pair, budget] = ceiling(sizes, budget)
        for scores in product(range(4), repeat=4):
            if any(scores[i] > scores[j] for i, j in edges):
                continue
            strict = all(scores[i] < scores[j] for i, j in edges)
            values = scores + (scores[repeat],)
            for i, x in enumerate(points):
                ahead = sum(s > values[i] for s in values)
                tied = values.count(values[i])
                if strict:
                    best[i] = min(best[i], ahead)
                for budget in range(1, len(values) + 1):
                    hits = min(tied, max(0, budget - ahead))
                    assert hits * upper[x] <= budget * tied
                    checks += 1
            for (pair, budget), limit in limits.items():
                cutoff = sorted(values, reverse=True)[budget-1]
                assert all(values[i] <= cutoff for i in pair)
                draws = budget - sum(v > cutoff for v in values)
                wins = sum(values[i] == cutoff for i in pair)
                assert success(values.count(cutoff), wins, draws) <= limit
                checks += 1
        assert best == [upper[x] - counts[x] for x in points]
    print("Small tie and rank checks", checks)


def prize_examples(rows, pixels, hits):
    record = 136_279_841
    target = coordinates(record)
    print("Known example", record, target)
    for p in (356_185_933, 391_596_763, 403_573_063):
        i = rows["p"].searchsorted(p)
        assert rows["p"][i] == p
        x = coordinates(p)
        assert x == tuple(int(v[0]) for v in features(rows[i:i+1], pixels[i:i+1]))
        print("Prize overlap leader", p, x)

    selected = hits > 32
    assert selected.sum() == 277_374
    pool, depth = rows[selected], hits[selected]
    cols = features(pool, pixels[selected])
    equal = np.logical_and.reduce([c == v for c, v in zip(cols, target, strict=True)])
    inclusive = np.logical_and.reduce([c >= v for c, v in zip(cols, target, strict=True)])
    strict = np.logical_and.reduce([c > v for c, v in zip(cols, target, strict=True)])
    counts, upper = histogram(cols)
    assert counts[target] == equal.sum() and upper[target] == inclusive.sum()
    assert upper[tuple(v+1 for v in target)] == strict.sum()
    print("Prize matches, ahead, higher on all", equal.sum(), inclusive.sum() - equal.sum(), strict.sum())
    for label, mask in (("equal", equal), ("higher on all", strict), ("ahead", inclusive & ~equal)):
        if mask.any():
            i = int(np.argmax(mask))
            p, k = int(pool["p"][i]), int(depth[i])
            assert coordinates(p) == tuple(int(v[i]) for v in cols)
            print(label, p, coordinates(p), "digits, k, q", digits(p), k, verify_divisor(p, k))


def main(directory):
    check_small()
    rows = records(directory / "records.bin")
    pixels = np.memmap(directory / "pixels.bin", mode="r", dtype=np.uint8).reshape(len(rows), 2)
    assert sha256(pixels).hexdigest() == PIXEL_DIGEST
    cut = rows["p"].searchsorted(RANGES[1][0])
    old = rows[:cut]
    selected = (old["k"] == 0) & (old["p"] != CENTER)
    selected_rows = old[selected]
    columns = features(selected_rows, pixels[:cut][selected])
    targets = {int(p): coordinates(int(p)) for p in REPORTS if RANGES[0][0] <= p < RANGES[0][1]}
    assert len(targets) == 20 and len(selected_rows) == 4_103_240
    for p, point in targets.items():
        i = selected_rows["p"].searchsorted(p)
        assert selected_rows["p"][i] == p and point == tuple(int(col[i]) for col in columns)
    for size in range(1, 4):
        bounds(columns[:size], targets)
    upper = bounds(columns, targets)
    historical_tail(selected_rows["p"], columns, upper, targets)

    hits = extended_hits(rows[cut:], directory / "more.bin")
    prize_examples(rows[cut:], pixels[cut:], hits)
    transfer(rows[cut:], pixels[cut:], hits)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable verification assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    main(parser.parse_args().directory)
