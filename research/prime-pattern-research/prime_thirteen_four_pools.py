"""Decode hypothetical noisy occupancy reports across 13 overlapping grid partitions."""

from argparse import ArgumentParser
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
from math import comb
from pathlib import Path
from time import process_time

import numpy as np
from flint import arb, ctx

from prime_thirteen_four_bins import CAPS, M, RATES, TARGET, ball, words
from prime_thirteen_four_pools_check import failure, verify


ROWS, FIELD = 13, 67
SENSITIVITY = F(19, 20)
FALSE = F(1, 20)
CUT = 11
SEED = 20261224827


def codebook(packed, positions):
    """Retain first uses of oriented words, then fill unused codes in rank order."""
    _, first = np.unique(packed, return_index=True)
    assert len(first) == 3_230_407
    free = np.ones(1 << 24, dtype=bool)
    free[packed] = False
    keys = np.full(M, 1 << 24, dtype="<u4")
    keys[positions[first]] = packed[first]
    # Only inspect as many labels as needed to fill the missing keys.
    keys[keys == 1 << 24] = np.flatnonzero(free[:M])[:M-len(first)]
    order = np.argsort(keys, kind="stable").astype("<u4")
    codes = keys[order]
    assert codes[-1] < 1 << 24 and np.all(codes[1:] > codes[:-1])
    recovered = np.empty_like(keys)
    recovered[order] = codes
    assert np.array_equal(keys, recovered)
    assert np.array_equal(recovered[positions[first]], packed[first])
    digest = sha256(keys).hexdigest()
    assert digest == "5c3d5b8016b2b3a79cc573d91396087c952370a2ebf6d41beb5821a46da7cc23"
    print("Original, assigned, ordered map SHA-256", len(first), M-len(first), digest, flush=True)
    return codes, order


def evaluate(codes):
    """Extrapolate degree-three rows in blocks. All intermediates fit in int16."""
    pools = np.empty((ROWS, len(codes)), dtype=np.uint8)
    for start in range(0, len(codes), 65536):
        block = codes[start:start+65536]
        part = pools[:, start:start+len(block)]
        for i in range(4):
            part[i] = (block >> (6*i)) & 63
        for i in range(4, ROWS):
            a, b, c, d = part[i-4:i].astype(np.int16)
            part[i] = (4*(d+b)-6*c-a) % FIELD
    return pools


def decode(pools, reports, threshold, k):
    counts = np.zeros(pools.shape[1], dtype=np.uint8)
    for row, flags in zip(pools, reports, strict=True):
        counts += flags[row]
    admitted = np.flatnonzero(counts >= threshold)
    order = np.argsort(-counts[admitted].astype(np.int16), kind="stable")
    return admitted[order[:k]], len(admitted)


def replay(path):
    start = process_time()
    codes, order = codebook(*words(path))
    pools = evaluate(codes)
    print("Table build including census CPU", process_time()-start)
    start = process_time()
    assert verify(codes, pools)
    loads = np.stack([np.bincount(row, minlength=FIELD) for row in pools])
    assert np.all(loads.sum(axis=1) == M)
    digest = sha256(pools).hexdigest()
    assert digest == "86c40217b8aa724f5b85ac1a5c0e283c67821dda3d4678df32f893eb80a9a10e"
    print("All symbols checked, CPU, nonempty pools, min, max, table SHA-256",
          pools.size, process_time()-start, np.count_nonzero(loads), loads[loads > 0].min(),
          loads.max(), digest, flush=True)

    rng = np.random.default_rng(SEED)
    steering = decoding = 0
    cases = 0

    def test(label, marks, flags):
        nonlocal decoding, cases
        before = process_time()
        chosen, admitted = decode(pools, flags, CUT, 18)
        selected = order[chosen]
        decoding += process_time()-before
        cases += 1
        ranks = np.flatnonzero(np.isin(selected, order[marks]))+1
        print(label, "marks, flags, admitted, winning ranks", len(marks),
              flags.sum(), admitted, ranks.tolist())
        return ranks, admitted

    for h in range(4):
        for nearby in ([True, False] if h else [True]):
            before = process_time()
            marks = np.arange(h) if nearby else np.sort(rng.choice(M, h, replace=False))
            actual = np.zeros((ROWS, FIELD), dtype=bool)
            for i, row in enumerate(pools):
                actual[i, row[marks]] = True
            noisy = actual ^ (rng.random(actual.shape) < float(FALSE))
            steering += process_time()-before
            ranks, admitted = test("exact", marks, actual)
            assert admitted == h == len(ranks)
            ranks, admitted = test("consecutive" if nearby else "random", marks, noisy)
            assert admitted == h == len(ranks)  # Regression for the fixed seven draws only.
    ranks, _ = test("common flip", marks, ~actual)
    assert not len(ranks)
    damaged = actual.copy()
    damaged[:3] = False
    ranks, _ = test("suppress three rows", marks, damaged)
    assert not len(ranks)
    print("Decodes, steering CPU, decoding CPU", cases, steering, decoding)


def mass(n, p, j):
    return comb(n, j)*p**j*(1-p)**(n-j)


@cache
def tails(n, p):
    values = [F(0)]*(n+2)
    for j in range(n, -1, -1):
        values[j] = values[j+1]+mass(n, p, j)
    assert values[0] == 1
    return values


def tail(n, p, t):
    return tails(n, p)[min(n+1, max(0, t))]


def overlap(h, j, tight):
    """Count false words with at least j coordinates in the union of true pools."""
    if j > 3*h:
        return 0
    cap = M-h
    if not tight:
        if j >= 4:
            cap = min(cap, comb(ROWS, 4)*h**4//comb(j, 4))
        return cap
    for d in range(1, min(4, j)+1):
        completions = h**d * 64**(4-d) - h
        cap = min(cap, comb(ROWS, d)*completions//comb(j, d))
    return cap


def spurious(h, f, t, tight=True):
    """Upper expected false acceptances, forcing all occupied pools positive."""
    previous = total = F(0)
    for j in range(3*h+1):
        price = tail(ROWS-j, f, t-j)
        assert price >= previous
        total += (price-previous)*overlap(h, j, tight)
        previous = price
    return total


@cache
def true_hit(h, t):
    """Bound the chance some true word earns at least t votes."""
    r = SENSITIVITY
    single = tail(ROWS, r, t)
    if h == 1:
        return single
    # The worst pair shares three independent reports.
    both = sum(mass(3, r, j)*tail(ROWS-3, r, t-j)**2 for j in range(4))
    lower = max(single, h*single-comb(h, 2)*both,
                h*single**2/(single+(h-1)*both))
    assert 0 <= lower <= 1
    return lower


@cache
def weighted(h, f, k):
    """Use the score actually attained by the best true word as a random cutoff."""
    avoid = [F(0)]
    for t in range(1, ROWS+1):
        avoid.append(max(F(0), 1-spurious(h, f, t)/k))
    assert all(a <= b for a, b in zip(avoid, avoid[1:]))
    at_cut = [F(0)]*(ROWS+2)
    remainder = F(0)
    for t in range(ROWS, 0, -1):
        at_cut[t] = true_hit(h, t)*avoid[t]+remainder
        remainder += true_hit(h, t)*(avoid[t]-avoid[t-1])
    return at_cut


def occupancy(prob):
    p = ball(prob)
    return [comb(M, h)*p**h*(1-p)**(M-h) for h in (1, 2, 3)]


def gross(masses, f, k, cutoff):
    return sum(mass_h*ball(weighted(h, f, k)[cutoff])
               for h, mass_h in enumerate(masses, 1))


def boundary(masses, k, target):
    # For a top-k list, lowering the cutoff can only add fallback positions.
    scale = 10**6
    low, high = 0, scale
    while high-low > 1:
        mid = (low+high)//2
        if gross(masses, F(mid, scale), k, 1) > target:
            low = mid
        else:
            high = mid
    assert gross(masses, F(low, scale), k, 1) > target
    assert gross(masses, F(high, scale), k, 1) < target
    return low


def planning():
    for h in range(1, 4):
        for t in range(1, ROWS+1):
            for f in (F(0), FALSE, F(1, 8), F(1)):
                base = spurious(h, f, t, False)
                assert min(F(1), base) == failure(M, h, t, f)
                assert spurious(h, f, t) <= base
        print("Active, hit floor, false mean ceiling, hit floor using one slot",
              h, float(true_hit(h, CUT)), float(spurious(h, FALSE, CUT)),
              float(weighted(h, FALSE, 1)[CUT]))
    for name, rate in RATES.items():
        masses = occupancy(rate)
        print(name, "mass of 1, 2, 3", *(float(v) for v in masses))
        for k in sorted((*CAPS, 8)):
            prices = [gross(masses, FALSE, k, t) for t in range(1, ROWS+1)]
            assert all(a >= b or a.overlaps(b) for a, b in zip(prices, prices[1:]))
            print(name, k, "cut 11, relaxed, ppm for half and fixed",
                  float(prices[CUT-1]), float(prices[0]),
                  boundary(masses, k, arb(1)/2), boundary(masses, k, ball(TARGET)))
        correlated = (1-(1-ball(rate))**M)*(1-ball(FALSE)*ROWS/3)
        print(name, "correlated 3-row erasure upper", float(correlated))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all assignment and probability checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("live", type=Path)
    args = parser.parse_args()
    with ctx.workprec(224):
        planning()
        replay(args.live)
