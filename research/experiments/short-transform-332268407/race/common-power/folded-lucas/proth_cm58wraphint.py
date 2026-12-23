"""Optimal short lists after binary diffusion on the actual 26-bit survivor set."""

from itertools import combinations
from math import comb
from random import Random
from time import process_time

from flint import arb, ctx
import numpy as np

from proth_cm58wrapcenter import N, SIZE, mask

BITS = 26
PICKS = 12


def adjacent(values, start, width, dtype):
    """One hypercube adjacency multiply, producing just one aligned block."""
    length = 1 << width
    result = np.zeros(length, dtype=dtype)
    for j in range(width):
        # Each half gets the values on the opposite side of the j-th bit.
        rows = values[start:start+length].reshape(-1, 2, 1 << j)
        result.reshape(rows.shape)[:] += rows[:, ::-1, :]
    for j in range(width, BITS):
        other = start ^ (1 << j)
        result += values[other:other+length]
    return result


def count_lists(live, width=18):
    """Count all optimal slots at Hamming distances 0, 1, 2 without sampling."""
    length = 1 << width
    one = np.empty(SIZE, dtype=np.uint8)
    for start in range(0, SIZE, length):
        one[start:start+length] = adjacent(live, start, width, np.uint8)
    assert int(one.sum()) == N*BITS
    totals = [N, 0, 0]
    second_total = 0
    smallest = SIZE
    checks = Random(202612174).sample(range(SIZE), 256)
    flips = [(1 << i) + (1 << j) for i, j in combinations(range(BITS), 2)]
    for start in range(0, SIZE, length):
        zero = live[start:start+length]
        first = one[start:start+length]
        second = adjacent(one, start, width, np.uint16)
        second -= BITS*zero
        assert not np.any(second & 1)
        second //= 2
        second_total += int(second.sum())
        smallest = min(smallest, int((zero+first+second).min()))
        for y in checks:
            if start <= y < start+length:
                assert one[y] == sum(int(live[y ^ (1 << i)]) for i in range(BITS))
                assert second[y-start] == sum(int(live[y ^ f]) for f in flips)
        used = np.minimum(first, PICKS-zero)
        totals[1] += int(used.sum())
        totals[2] += int(np.minimum(second, PICKS-zero-used).sum())
    assert second_total == N*comb(BITS, 2)
    assert smallest >= PICKS and sum(totals) == PICKS*SIZE
    print("Minimum live count through distance two", smallest)
    print("Selected slots by distance", totals)
    return totals


def recall(totals, correct):
    return sum(count * correct**(BITS-d) * (1-correct)**d
               for d, count in enumerate(totals))/N


def model(mean):
    """P(nonempty), P(nonempty and all other primes missed), independent prior."""
    p = arb(mean)/N
    empty = (1-p)**N
    return 1-empty, N*((1-p)**PICKS-empty)/(N-PICKS)


def bracket(totals, available, miss):
    """Enclose threshold accuracy between two millionths, verified with balls."""
    low, high = 500_000, 1_000_000
    while high-low > 1:
        mid = (low+high)//2
        success = available-miss*(1-recall(totals, arb(mid)/1_000_000))
        if success > arb(1)/2:
            high = mid
        else:
            assert success < arb(1)/2
            low = mid
    return low, high


def benchmark(totals):
    assert (recall(totals, arb(1)/2)-arb(PICKS)/N).contains(0)
    assert recall(totals, arb(1)) == 1
    print("Single target threshold, millionths", bracket(totals, arb(1), arb(1)))
    for mean in ("1.78825", "1.5"):
        available, miss = model(mean)
        print("Mean, availability, accuracy threshold in millionths",
              mean, available.str(13), bracket(totals, available, miss))
        for a in (50, 75, 80, 85, 90, 92, 94, 95, 96, 100):
            found = recall(totals, arb(a)/100)
            success = available-miss*(1-found)
            print("Correct %, recall, discovery", a, found.str(11), success.str(11))
        required = 1-(available-arb(1)/2)/miss
        base = arb(PICKS)/N
        binary_kl = required*(required/base).log()+(1-required)*((1-required)/(1-base)).log()
        print("Required recall, information lower bound in bits", required.str(11),
              (binary_kl/arb(2).log()).str(11))


def erased(live):
    """Exact recovery when only a fixed group of digits is revealed, without error."""
    available, miss = model("1.78825")
    for visible in range(18, 22):
        high = live.reshape(1 << visible, -1).sum(axis=1, dtype=np.uint16)
        low = live.reshape(-1, 1 << visible).sum(axis=0, dtype=np.uint16)
        for name, counts in (("high", high), ("low", low)):
            used = int(np.minimum(counts, PICKS).sum())
            found = arb(used)/N
            print("Revealed, side, covered, recall, discovery", visible, name, used,
                  found.str(11), (available-miss*(1-found)).str(11))


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 160
    start = process_time()
    live = np.frombuffer(mask(), dtype=np.uint8)
    loaded = process_time()
    totals = count_lists(live)
    counted = process_time()
    benchmark(totals)
    erased(live)
    print("CPU loading, Hamming counts, evaluation", loaded-start, counted-loaded,
          process_time()-counted)
