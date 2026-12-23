"""Density-only hit guarantees for balanced, partially independent odd walks."""

from itertools import product
from math import factorial
from random import Random
from time import process_time

from flint import arb, ctx, nmod_poly
import numpy as np

from grid_select_fourier import reduced_grid


SIZE_BITS = 332_192_810
BUDGET = 79_801_519
FIELD = 1 << 12
POLYNOMIAL = FIELD + 2**6 + 2**4 + 2 + 1


def floor_success(probability, total, blocks):
    short, extra = divmod(total, blocks)

    def miss(length):
        return 1 - length*probability + (length*(length-1)//2)*probability**2

    return 1 - miss(short)**(blocks-extra)*miss(short+1)**extra


def budget():
    two = arb(2)
    lower = 2*(1-two**-47)/((SIZE_BITS+1)*two.log())
    upper = 2*(1+two**-47)/(SIZE_BITS*two.log())
    # Allow exceptional step draws, duplicate abort and one witness failure.
    loss = two**-38 + two**-490
    half = arb("0.5")
    for blocks in (2, 4, 8, 16, 64, 256, 1024, 2048, 4096):
        left, right = BUDGET-1, 83_000_000
        assert right*upper < 1
        while right-left > 1:
            mid = (right+left)//2
            if floor_success(lower, mid, blocks)-loss > half:
                right = mid
            else:
                left = mid
        assert floor_success(lower, left, blocks)-loss < half
        assert floor_success(lower, right, blocks)-loss > half
        print("Independent walks, sufficient budget, excess", blocks, right, right-BUDGET)

    # Ten-wise independence fixes terms through order ten.
    tail = (BUDGET*upper)**11/factorial(11)
    exact = floor_success(lower, BUDGET, FIELD)
    certified = exact-tail-loss
    assert certified > arb("0.50000000103")
    print("Independent lower, order-eleven error, full guarantee",
          exact.str(17), tail.str(14), certified.str(17))
    assert BUDGET/(two**221_243_944) < two**-100
    finite = 1 - (1-upper/(1-two**-100))**(BUDGET-1)
    assert finite < half
    assert 1-(1-lower)**BUDGET-loss > half
    print("One fewer, upper for uniform random marked set", finite.str(18))
    bits = SIZE_BITS-511*216_697-1
    print("Maximum random bits for 4096 walks", 120*((2*bits-1+11)//12))


def all_masks():
    """Enumerate every marked set, every length and every odd walk modulo eight."""
    size = 8
    sets = np.arange(1 << size)[:, None]
    marked = (sets >> np.arange(size)) & 1
    density = marked.mean(axis=1)
    energies = []
    for level in range(4):
        conditional = marked.reshape(len(sets), -1, 1 << level).mean(axis=1)
        energies.append((conditional**2).mean(axis=1))
    paths = [(a+b*np.arange(size)) % size
             for a, b in product(range(size), range(1, size, 2))]
    hits = np.cumsum(marked[:, paths], axis=2)
    for length in range(1, size+1):
        counts = hits[:, :, length-1]
        pairs = (counts*(counts-1)).mean(axis=1)
        predicted = length*(length-1)*density**2
        joint = length*(length-1)
        for level in range(1, 4):
            sizes = np.bincount(np.arange(length) % (1 << level))
            current = int((sizes*(sizes-1)).sum())
            assert 2*current <= joint
            predicted += (2*current-joint)*(energies[level]-energies[level-1])
            joint = current
        assert np.array_equal(predicted, pairs)
        assert np.all(pairs <= length*(length-1)*density**2)
        assert np.all((counts > 0).mean(axis=1) >= length*density-pairs/2)
    print("Exact pair identities, total marked walks", len(sets)*size, hits.size)
    # Periodic repetition of these seven marks preserves the counterexample.
    selected = {10, 22, 24, 44, 47, 51, 52}
    good = sum(any((a+b*i) % 64 in selected for i in range(6))
               for a in range(64) for b in range(1, 64, 2))
    assert good == 1020 and good/2048 < 0.5 < 1-(57/64)**6
    print("One walk versus IID at 7/64", good/2048, 1-(57/64)**6)


def reduced():
    """Compute every start at once as a cyclic bitmask, then check by sorted gaps."""
    _, _, marked = reduced_grid()
    size = len(marked)
    mask = int.from_bytes(np.packbits(marked, bitorder="little"), "little")
    full = (1 << size)-1
    density = mask.bit_count()/size
    sums = np.zeros(9, dtype=np.int64)
    for step in range(1, size, 2):
        active = 0
        for i in range(8):
            shift = (step*i) % size
            active |= (mask >> shift) | ((mask << (size-shift)) & full)
            sums[i+1] += active.bit_count()
    # As the odd steps range over all units their inverses have the same list.
    marked_at = np.flatnonzero(marked)
    avoid = np.zeros_like(sums)
    for start in range(1, size, 128):
        steps = np.arange(start, start+128, 2)
        positions = np.sort(steps[:, None]*marked_at % size, axis=1)
        gaps = np.diff(positions, axis=1, append=positions[:, :1]+size)
        for length in range(1, 9):
            avoid[length] += np.maximum(gaps-length, 0).sum()
    total = size**2//2
    assert np.all(sums[1:]+avoid[1:] == total)
    for length in (2, 4, 5, 6, 8):
        bound = floor_success(density, length, 1)
        assert sums[length]/total >= bound
        print("Length, hit count, true chance, bound, IID", length, int(sums[length]),
              sums[length]/total, bound, 1-(1-density)**length)


def multiply(a, b):
    """Polynomial arithmetic in the 4,096-element field used for sampling."""
    value = 0
    while b:
        if b & 1:
            value ^= a
        a <<= 1
        if a & FIELD:
            a ^= POLYNOMIAL
        b >>= 1
    return value


def evaluate(coefficients, x):
    value = 0
    for coefficient in reversed(coefficients):
        value = multiply(value, x) ^ coefficient
    return value


def seeds():
    """Small labels use 27 bits per walk. Check all 4,096 evaluation points."""
    def poly(x):
        return nmod_poly([(x >> i) & 1 for i in range(x.bit_length())], 2)

    modulus = poly(POLYNOMIAL)
    assert modulus.factor()[1] == [(modulus, 1)]
    rng = Random(20261219)
    words = [[rng.randrange(FIELD) for _ in range(10)] for _ in range(3)]
    starts = []
    for x in range(FIELD):
        values = [evaluate(row, x) for row in words]
        if x % 97 == 0:
            for row, value in zip(words, values):
                independent = sum(poly(a)*poly(x)**j for j, a in enumerate(row)) % modulus
                assert independent == poly(value)
        seed = sum(value << (12*j) for j, value in enumerate(values))
        start = seed % (1 << 14)
        step = 2*((seed >> 14) % (1 << 13))+1
        assert 0 <= start < 2**14 and 0 < step < 2**14 and step % 2
        starts.append((start, step))
    print("Walk parameters, distinct pairs in sample", len(starts), len(set(starts)))


if __name__ == "__main__":
    ctx.prec = 192
    ctx.threads = 1
    start_time = process_time()
    budget()
    all_masks()
    reduced()
    seeds()
    print("CPU seconds", process_time()-start_time)
