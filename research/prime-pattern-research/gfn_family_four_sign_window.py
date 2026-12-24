"""Frozen masks and exact survival ceilings on the unit-weighted quadratic grid."""

from fractions import Fraction
from time import process_time

import numpy as np

import gfn_family_four_sign_recount as census


def first_weight(limits, index, scalar):
    first = np.full(len(index), 3, dtype=np.uint16)
    for k in (2, 1, 0):
        first[scalar <= limits[:, k][index]] = k
    return first


def line_counts(live, interior):
    """Immediate 12 neighbors and a second, nonoverlapping control ring."""
    counts = np.zeros_like(live, dtype=np.uint16)
    far = live.copy()
    for distance in range(1, 7):
        for side in (-1, 1):
            counts += np.roll(live, side*distance, axis=1)
            far &= np.roll(live, side*(distance+6), axis=1)
    counts[:, ~interior] = 13
    far[:, ~interior] = False
    return counts, far


def features(a, b, limits, index, scalar, live):
    independent = first_weight(limits[:, :3], index, scalar)
    coupled = first_weight(limits[:, 3:], index, scalar)
    assert np.all(independent <= coupled) and independent.max() == 2
    assert np.count_nonzero(live[:, independent == 0]) == 1_368_070
    assert np.count_nonzero(live[:, independent <= 1]) == 3_197_433
    assert np.count_nonzero(live) == 5_026_918
    assert np.count_nonzero((coupled < 3) & live.all(axis=0)) == 669_232
    stride = 1+(a % 2).astype(np.uint32)
    assert np.all((index[1:] != index[:-1]) | (np.diff(scalar) == stride[index[:-1]]))
    interior = np.zeros(len(index), dtype=bool)
    interior[12:-12] = index[24:] == index[:-24]
    counts, far = line_counts(live, interior)
    for j in np.linspace(0, len(index)-1, 4093, dtype=int):
        left = np.searchsorted(index, index[j], side="left")
        right = np.searchsorted(index, index[j], side="right")
        available = left+12 <= j < right-12
        assert interior[j] == available
        for sign in (0, 1):
            line = live[sign]
            if available:
                assert counts[sign, j] == sum(int(line[j+i])+int(line[j-i]) for i in range(1, 7))
                expected = line[j] and all(line[j+i] and line[j-i] for i in range(7, 13))
                assert far[sign, j] == expected
            else:
                assert counts[sign, j] == 13 and not far[sign, j]
    # Pack cell labels once. Window results never enter these features.
    positive = (a*a > 2*b*b)[index]
    common = independent + 4*coupled + 16*positive.astype(np.uint16)
    common += 32*(a % 2 == 0)[index].astype(np.uint16)
    code = counts*256 + 4096*far.astype(np.uint16) + common
    code[1] += 64
    code += 128*live[::-1].astype(np.uint16)
    assert code.max() < 8192
    return code


def optimal_half(sizes, passes):
    """Exact fractional optimum and dual for half the entering population."""
    cells = [(int(n), int(h)) for n, h in zip(sizes, passes, strict=True) if n]
    costs = sorted(((Fraction(h, n), n) for n, h in cells), reverse=True)
    total, hits = int(sizes.sum()), int(passes.sum())
    quota = total//2
    left, reward = quota, Fraction()
    for rate, size in costs:
        taken = min(left, size)
        reward += taken*rate
        left -= taken
        if left == 0:
            break
    # Any threshold r bounds the gain above r times the quota by all
    # positive cell surpluses, including those on cells we did not choose.
    bound = quota*rate+sum(max(0, h-n*rate) for n, h in cells)
    assert left == 0 and reward == bound
    lift = reward*total/(quota*hits)-1
    print("Best half: cells, picks, expected passes, maximum lift %",
          len(cells), quota, f"{float(reward):.4f}", f"{float(100*lift):.7f}")


def report(code, live, after, lower):
    sizes, passes = [np.bincount(code[mask], minlength=8192) for mask in (live, after)]
    assert np.all(passes <= sizes)
    keys = np.arange(len(sizes))
    used = keys[sizes > 0]
    near = (keys//256) % 16
    interior = near < 13
    totals = int(sizes.sum()), int(passes.sum())
    print("Depth, entering, retained, fraction, heuristic", lower+1, *totals,
          f"{totals[1]/totals[0]:.9f}", f"{lower/(lower+1):.9f}")
    both = live.all(axis=0)
    n = int(both.sum())
    m, p = map(int, after[:, both].sum(axis=1))
    intact = int(after.all(axis=0).sum())
    print("Pairs entering, minus, plus, both, both fraction, product",
          n, m, p, intact, f"{intact/n:.9f}", f"{m*p/n**2:.9f}")
    chosen = set()

    def group(name, mask, population=None):
        start = int(sizes[mask].sum())
        end = int(passes[mask].sum())
        if population is None:
            all_start, all_end = totals
        else:
            assert not np.any(mask[used] & ~population[used])
            all_start, all_end = int(sizes[population].sum()), int(passes[population].sum())
        lift = Fraction(end*all_start, start*all_end)-1
        if start >= 10_000 and lift >= Fraction(1, 100):
            chosen.add(name)
        print(name, start, end, f"{float(lift*100):+.7f}")

    print("Feature, entered, passed, relative lift %")
    group("interior", interior, interior)
    group("line13", near == 12, interior)
    group("far", (keys & 4096) != 0, interior)
    for bit, labels in ((16, ("negative", "positive")), (32, ("odd", "even")),
                        (64, ("minus", "plus")), (128, ("single", "intact"))):
        for value, label in enumerate(labels):
            group(label, (keys & bit) == value*bit)
    for k in range(3):
        group(f"first{k}", keys % 4 == k)
    for k in range(4):
        group(f"coupled{k}", (keys//4) % 4 == k)
    optimal_half(sizes, passes)
    return chosen


def main():
    start = process_time()
    a, b, _, limits, index, scalar = census.census()
    live = census.screen(a, b, index, scalar)
    code = features(a, b, limits, index, scalar, live)
    selected = []
    for lower in (36, 37):
        step = census.screen(a, b, index, scalar, lower, lower+1)
        after = step & live
        selected.append(report(code, live, after, lower))
        live = after
        print("Cumulative CPU seconds", round(process_time()-start, 3))
    print("Masks meeting the threshold twice", sorted(set.intersection(*selected)))
    print("Depth 38 retention from 36, heuristic, conditional stock at 86",
          f"{live.sum()/5_026_918:.9f}", f"{36/38:.9f}", int(live.sum())*38//86)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Checks must be enabled")
    main()
