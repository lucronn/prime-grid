"""Transfer local survival scores to new directions at the next bit cutoff."""

from fractions import Fraction
from math import isqrt
from time import process_time

import numpy as np

import gfn_family_four_sign_recount as census
from gfn_family_four_sign_window import first_weight, line_counts


BLOCKS = 64
CELLS = 14*2*2*3*2*2*2*3
DRAWS = 9999
QUOTA = Fraction(1_522_712, 2_108_872)


def groups(norm):
    """All directions of the same height have the same squarefree class."""
    largest = int(norm.max())
    reduced = np.arange(largest+1, dtype=np.int32)
    for root in range(2, isqrt(largest)+1):
        square = root*root
        numbers = np.arange(square, largest+1, square, dtype=np.int32)
        reduced[numbers] = numbers//square  # Last square divisor is the largest.
    classes = reduced[norm]
    assert np.all(np.square(np.sqrt(norm//classes).astype(np.int64))*classes == norm)
    rng = np.random.default_rng(2026122364)
    return rng.integers(BLOCKS, size=largest+1, dtype=np.int32)[classes]


def check_codes(code, a, b, limits, index, scalar, previous, live):
    """Recompute individual cell keys without rolling or using packed flags."""
    for col in np.linspace(0, len(index)-1, 4093, dtype=int):
        row = index[col]
        weight = next(k for k in range(3) if scalar[col] <= limits[row, k])
        positive = int(int(a[row])**2 > 2*int(b[row])**2)
        even = int(a[row] % 2 == 0)
        inside = 12 <= col < len(index)-12 and index[col-12] == index[col+12]
        for side in (0, 1):
            close, recently, far = 13, False, False
            if inside:
                near_ids = [col+d for d in range(-6, 7) if d]
                close = sum(int(live[side, i]) for i in near_ids)
                recently = any(previous[side, i] and not live[side, i] for i in near_ids)
                far = live[side, col] and all(
                    live[side, col+d] for d in range(-12, 13) if abs(d) > 6
                )
            opposite = int(previous[1-side, col])+int(live[1-side, col])
            expected = close*288+144*recently+72*far+24*opposite
            expected += 12*side+6*positive+3*even+weight
            assert expected == code[side, col]


def table(block, feature, live):
    counts = np.zeros(BLOCKS*CELLS, dtype=np.int64)
    for code, mask in zip(feature, live, strict=True):
        slots = block[mask]*CELLS+code[mask]
        counts += np.bincount(slots, minlength=len(counts))
    assert counts.sum() == live.sum()
    return counts.reshape(BLOCKS, CELLS)


def encode(common, interior, previous, live):
    """Build both signs using only information known on entering a window."""
    near, far = line_counts(live, interior)
    lost, _ = line_counts(previous & ~live, interior)
    recently = (lost > 0) & interior
    opposite = previous[::-1].astype(np.uint16)+live[::-1]
    code = (near*2+recently)*2+far
    code = (code*3+opposite)*2
    code[1] += 1
    code = code*12+common
    assert code.max() < CELLS
    return code


def cut(sizes, rates, budget):
    """Take whole cells ahead of a cutoff, then a uniform share of all ties."""
    ordered = sorted(rates, key=rates.get, reverse=True)
    left = budget
    for cell in ordered:
        left -= int(sizes[cell])
        if left <= 0:
            break
    threshold = rates[cell]
    above = [i for i in rates if rates[i] > threshold]
    tied = [i for i in rates if rates[i] == threshold]
    fraction = Fraction(budget-int(sizes[above].sum()), int(sizes[tied].sum()))
    assert 0 < fraction <= 1
    return above, tied, fraction, threshold


def diagnostics(n, h, a, t, picked, fraction, seed):
    """Shuffle binary labels within blocks, respecting fractional ties."""
    rng = np.random.default_rng(seed)
    observed = picked.sum()
    null = np.zeros(DRAWS)
    for size, hits, full, tie in zip(n, h, a, t, strict=True):
        good = rng.hypergeometric(hits, size-hits, full, size=DRAWS)
        null += good
        if tie:
            null += fraction*rng.hypergeometric(hits-good, size-full-hits+good, tie)
    tail = (1+int(np.count_nonzero(null >= observed-1e-8)))/(DRAWS+1)
    indices = rng.integers(len(n), size=(DRAWS, len(n)))

    def sample(values):
        return values[indices].sum(axis=1)

    relative = sample(picked)*sample(n)/(sample(a+fraction*t)*sample(h))
    low, high = np.quantile(100*(relative-1), [.025, .975])
    print("Block interval %, shuffled upper tail", f"{low:.7f}", f"{high:.7f}", f"{tail:.5f}")


def score(learn, passed, entrants, outcomes, seed):
    n, h = learn.sum(axis=0), passed.sum(axis=0)
    sizes, hits = entrants.sum(axis=0), outcomes.sum(axis=0)
    mean = Fraction(int(h.sum()), int(n.sum()))
    cells = np.flatnonzero(sizes)
    rates = {i: (int(h[i])+1024*mean)/(int(n[i])+1024) for i in cells}
    total, passed_total = int(sizes.sum()), int(hits.sum())
    budget = int(QUOTA*total)
    above, tied, share, _ = cut(sizes, rates, budget)
    observed = int(hits[above].sum())+share*int(hits[tied].sum())
    expected = Fraction(budget*passed_total, total)
    print("Train, test, passes, cells, quota", int(n.sum()), total, passed_total, len(cells), budget)
    print("Picks passing, random, recall %, relative lift %", f"{float(observed):.4f}",
          f"{float(expected):.4f}", f"{float(100*observed/passed_total):.5f}",
          f"{float(100*(observed/expected-1)):+.7f}")
    a, t = (entrants[:, group].sum(axis=1) for group in (above, tied))
    picked = outcomes[:, above].sum(axis=1)+float(share)*outcomes[:, tied].sum(axis=1)
    assert abs(picked.sum()-float(observed)) < 1e-8
    diagnostics(entrants.sum(axis=1), outcomes.sum(axis=1), a, t, picked, float(share), seed)

    oracle = {i: Fraction(int(hits[i]), int(sizes[i])) for i in cells}
    top, last, part, r = cut(sizes, oracle, budget)
    best = int(hits[top].sum())+part*int(hits[last].sum())
    dual = budget*r+sum(max(0, int(hits[i])-r*int(sizes[i])) for i in cells)
    assert observed <= best == dual
    print("Hindsight lift ceiling %", f"{float(100*(best/expected-1)):.7f}")
    return observed, expected, best


def main():
    start = process_time()
    a, b, norm, limits, index, scalar = census.census()
    block = groups(norm)[index]
    weight = first_weight(limits[:, :3], index, scalar)
    assert weight.max() == 2
    common = weight+3*(a % 2 == 0)[index].astype(np.uint16)
    common += 6*(a*a > 2*b*b)[index].astype(np.uint16)
    interior = np.zeros(len(index), dtype=bool)
    interior[12:-12] = index[:-24] == index[24:]
    previous = census.screen(a, b, index, scalar, 25, 35)
    live = previous & census.screen(a, b, index, scalar, 35, 36)
    assert live.sum() == 5_026_918
    history = []
    analysis = 0
    for depth, count in ((36, 4_898_905), (37, 4_772_712)):
        before = process_time()
        code = encode(common, interior, previous, live)
        check_codes(code, a, b, limits, index, scalar, previous, live)
        entrants = table(block, code, live)
        analysis += process_time()-before
        after = live & census.screen(a, b, index, scalar, depth, depth+1)
        before = process_time()
        assert after.sum() == count
        outcomes = table(block, code, after)
        assert np.all(outcomes <= entrants)
        history.append((entrants, outcomes))
        # Check the encoded centered line by independent shifted intersections.
        complete = live & interior
        for distance in range(1, 7):
            complete &= np.roll(live, distance, axis=1) & np.roll(live, -distance, axis=1)
        assert np.array_equal(complete, live & (code//(CELLS//14) == 12))
        print("Depth, full lines entering, passing, interior entering, passing", depth,
              complete.sum(), (complete & after).sum(), live[:, interior].sum(),
              after[:, interior].sum())
        previous, live = live, after
        analysis += process_time()-before

    before = process_time()
    (learn, passed), (entrants, outcomes) = history
    half = np.arange(BLOCKS) < BLOCKS//2
    scores = []
    for side, train in enumerate((half, ~half)):
        print("Train half", side)
        scores.append(score(learn[train], passed[train], entrants[~train],
                            outcomes[~train], 2026122370+side))
    actual, expected, ceiling = map(sum, zip(*scores, strict=True))
    print("Combined excess, lift %, ceiling %", f"{float(actual-expected):+.4f}",
          f"{float(100*(actual/expected-1)):+.7f}", f"{float(100*(ceiling/expected-1)):.7f}")
    print("CPU seconds for features, tables, line checks and scoring", round(analysis+process_time()-before, 4))
    print("Total CPU seconds after imports", round(process_time()-start, 4))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Checks must be enabled")
    main()
