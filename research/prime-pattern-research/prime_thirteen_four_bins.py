"""Measure what one full-grid prime-occupancy bit per reflected pattern could do."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from time import process_time

import numpy as np
from flint import arb, ctx

from gfn_family_four_even_census import REFERENCE
from gfn_family_four_even_order import ball, load
from prime_thirteen_four_mirrors import RADIUS, grid, reflections


M = 4_093_353
P = Fraction("1.781072417990198")*40
RATES = {"nominal": P/332192639, "stress": P*Fraction(".99")/333190935}
TARGET = Fraction(".503103347065061")
CAPS = (1, 12, 14, 18)


def words(path):
    live = load(path, "<u8", REFERENCE[40][2])
    assert len(live) == M and np.all(live[:-1] < live[1:])
    with redirect_stdout(None):
        initial, passed, board = grid()
    indices = initial.searchsorted(live).astype(np.int32)
    assert np.array_equal(initial[indices], live) and passed[indices].all()
    valid = np.ones(len(passed), dtype=bool)
    for view in (board, board.T):
        valid[view[:RADIUS]] = valid[view[-RADIUS:]] = False
    first = np.full(len(passed), board.size, dtype=np.int32)
    np.minimum.at(first, board.ravel(), np.arange(board.size, dtype=np.int32))
    positions = np.flatnonzero(valid[indices]).astype(np.int32)
    ranks = indices[positions]
    cells = first[ranks]
    assert np.array_equal(board.ravel()[cells], ranks)
    for axis in np.divmod(cells, len(board)):
        assert axis.min() >= RADIUS and axis.max() < len(board)-RADIUS
    digest = sha256(initial[ranks])
    del first, live, indices, initial, valid
    packed = np.empty(len(cells), dtype="<u4")
    for start in range(0, len(cells), 131072):
        part = cells[start:start+131072]
        packed[start:start+len(part)] = reflections(board, passed, part)
    digest.update(packed)
    print("Interior, edge, products and words SHA-256", len(cells), M-len(cells), digest.hexdigest())
    assert digest.hexdigest() == "15b0d18008b15c7d93364fffa3a2d87f559172ac9ad2357a6bab9b2920d00b14"
    return packed, positions


def histograms(path):
    packed, _ = words(path)
    edge = M-len(packed)

    def tally(key):
        sizes = np.bincount(key)
        frequency = np.bincount(sizes)
        frequency[1] += edge
        result = {int(m): int(frequency[m]) for m in np.flatnonzero(frequency) if m}
        assert sum(m*c for m, c in result.items()) == M
        return result

    by_axis = np.zeros_like(packed)
    by_radius = np.zeros_like(packed)
    for i in range(4):
        by_axis += 7**i*np.bitwise_count((packed >> (6*i)) & 63).astype(np.uint32)
    for j in range(6):
        by_radius += 5**j*np.bitwise_count((packed >> j) & 0x41041).astype(np.uint32)
    result = {"total": tally(np.bitwise_count(packed)), "axes": tally(by_axis),
              "radii": tally(by_radius)}
    del by_axis, by_radius
    for r in range(1, RADIUS+1):
        mask = (1 << r)-1
        key = np.zeros_like(packed)
        for i in range(4):
            key |= ((packed >> (6*i)) & mask) << (i*r)
        result[f"oriented{r}"] = tally(key)
        # Minimize over the two independent swaps of undirected lines.
        for shift in (0, 2*r):
            changed = ((key ^ (key >> r)) & (mask << shift))
            swapped = key ^ changed ^ (changed << r)
            np.minimum(key, swapped, out=key)
        result[f"square{r}"] = tally(key)
    return result


def verified(path, check):
    start = process_time()
    data = histograms(path)
    print("Class census CPU", process_time()-start)
    digest = sha256()
    for name, values in data.items():
        digest.update(name.encode())
        digest.update(np.asarray(sorted(values.items()), dtype="<u8").tobytes())
    print("Class histogram SHA-256", digest.hexdigest(), flush=True)
    assert digest.hexdigest() == "fe797204aad3be97d8511040e30db04b0383f4e431bed3fce3bc57b49b07dadc"
    if check:
        from prime_thirteen_four_bins_check import histograms as verify

        start = process_time()
        with redirect_stdout(None):
            independent = verify(path)
        assert data == independent
        print("Independent census matched, CPU", process_time()-start, flush=True)
    return data


def perfect(hist, p, k):
    """First occupied class in ascending size order. A report gives no count."""
    q = 1-p
    clear = arb(1)
    hit = arb(0)
    for m, c in sorted(hist.items()):
        empty = q**m
        none = empty**c
        chance = (1-q**min(k, m))/(1-empty)
        hit += clear*(1-none)*chance
        clear *= none
    return hit


def first_quota(hist, p, target):
    """Invert the piecewise affine function of q**k, also checking both neighbors."""
    q = 1-p
    previous = 0
    subtotal = arb(0)
    weight = perfect(hist, p, 1)/p
    for m, c in sorted(hist.items()):
        if subtotal+weight*(1-q**m) >= target:
            need = (1-(target-subtotal)/weight).log()/q.log()
            quota = int(need.ceil().unique_fmpz())
            assert 1 <= quota <= m
            assert perfect(hist, p, quota-1) < target <= perfect(hist, p, quota)
            return quota
        mass = q**previous*(1-q**(m*c))
        weight -= mass/(1-q**m)
        subtotal += mass
        previous += m*c
    raise ValueError("Whole inventory cannot support target")


def score(data):
    k = 18
    print("Partition, classes, largest, covered slots, marginal-only upper for 18")
    for name, hist in data.items():
        capacity = sum(min(k, m)*c for m, c in hist.items())
        print(name, sum(hist.values()), max(hist), capacity,
              float(min(1, RATES["nominal"]*capacity)))
    for rate, fraction in RATES.items():
        p = ball(fraction)
        print("Model, p, total mass, occupied chance", rate, float(p), float(M*p), float(1-(1-p)**M))
        print("Partition, perfect presence at caps 1,12,14,18, count upper at 18, first k at .5 and fixed debit")
        for name, hist in data.items():
            chances = [perfect(hist, p, j) for j in CAPS]
            # Additional chance from counts over the best one-hit-per-class bound.
            extra = k*p**2*sum(c*(m-1) for m, c in hist.items() if m > k)/2
            count_upper = chances[-1]+extra
            assert count_upper < .5 or chances[-1] > .5
            assert count_upper < ball(TARGET) or chances[-1] > ball(TARGET)
            quotas = [first_quota(hist, p, t) for t in (arb(1)/2, ball(TARGET))]
            print(name, *(round(float(x), 10) for x in [*chances, count_upper]), *quotas)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all census and probability checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("live", type=Path, help="Published 40-bit sorted survivor file")
    parser.add_argument("--check", action="store_true", help="Replay by independent 2D window counts")
    args = parser.parse_args()
    with ctx.workprec(224):
        score(verified(args.live, args.check))
