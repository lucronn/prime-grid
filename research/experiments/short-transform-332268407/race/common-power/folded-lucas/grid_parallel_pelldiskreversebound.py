"""Verify exact support of the unscreened reverse map after binary cancellation."""

from collections import defaultdict
from time import process_time

from flint import ctx

from grid_parallel_pelldisk import SHIFT, M, T, build_z
from grid_parallel_pelldisklead import DEPTH
from grid_parallel_pelldisklowrank import gray
from grid_parallel_pelldisksecond import predecessors


def excess(index, place, size):
    """Order excess at the chosen place, in units of the integer b."""
    mask = gray(index)
    order = 0
    while mask:
        bit = mask & -mask
        modulus = 4 * bit
        order += bit - min(place % modulus, (-1 - place) % modulus)
        mask -= bit
    minimum = (gray(index).bit_count() - index) // 2
    return 2 * size * (order - minimum) + place * (place + 1) - index * (index + 1)


def predicted_rows(k, place, size):
    """Largest surviving b for every occupied row, without walking any paths."""
    maxima = {}
    for index in range(size):
        loss = excess(index, place, size)
        assert loss >= 0
        if loss < k:
            maxima[index] = k - loss
    width = 1
    while 2 * width <= size and 3 * size * (2 * width - 1) < k:
        width *= 2
    start = place // width * width
    assert all(index in maxima for index in range(start, start + width))
    return maxima


def reverse_step(size, requests):
    """XOR all predecessor incidences with positive numerator."""
    result = set()
    for row, cost in requests:
        for _, index, remaining in predecessors(size, row, cost):
            term = (index, remaining)
            if term in result:
                result.remove(term)
            else:
                result.add(term)
    return result


def row_maxima(requests):
    maxima = {}
    for row, cost in requests:
        maxima[row] = max(maxima.get(row, 0), cost)
    return maxima


def reduced():
    labels = pairs = rows = terms = combined = 0
    for depth in range(5, 14):
        # k^2 divisible by 2^(depth+1) and 0 < k < 2^(depth-1).
        stride = 1 << ((depth + 2) // 2)
        requests = {k: {(k, k)} for k in range(stride, 1 << (depth - 1), stride)}
        labels += len(requests)
        for h in reversed(range(depth)):
            size = 1 << h
            prefixes = defaultdict(set)
            for k, previous in requests.items():
                result = reverse_step(2 * size, previous)
                requests[k] = result
                residue = k % (2 * size)
                place = min(residue, 2 * size - 1 - residue)
                expected = predicted_rows(k, place, size)
                assert row_maxima(result) == expected
                pairs += 1
                rows += len(expected)
                terms += len(result)
                # Ascending k means this is the largest label in its prefix.
                if prefixes[place]:
                    combined += 1
                prefixes[place] ^= result
                assert row_maxima(prefixes[place]) == expected
    print(
        "Labels, label/cut pairs, occupied rows, requests", labels, pairs, rows, terms
    )
    print("Multi-label XOR prefixes", combined)


def prize():
    """Certify the minimum label used in the bounds without building the full sieve."""
    z = build_z()
    assert 0 < z < 1 << (M - SHIFT) and z % 2 == 1
    factors = (13, 19, 120907, 11)
    for t, p in enumerate(factors):
        assert 1 < p <= T
        assert (1 + pow(2, SHIFT, p) * (z % p) + pow(2, M, p) * (1 + 15 * t)) % p == 0
    minimum = 1 + 15 * len(factors)
    assert minimum == 61 and 2 * (SHIFT - 2) >= DEPTH + 1

    # Compare 3 * 2^(h+r) to minimum * 2^(M-2) using short integers.
    for h, r in ((M - 128, 130), (166_096_405, 166_096_405)):
        assert r <= h <= M - 3
        assert 3 << (h + r - M + 2) < minimum
        print("Reverse steps, cut depth, forced row count at least 2^", DEPTH - h, h, r)
    for h in (SHIFT - 3, 166_096_417):
        assert h <= SHIFT - 3
        exponent = M - h - 4
        assert exponent >= 0 and exponent + minimum.bit_length() <= h
        print("Cut depth, strictly more than 61 times 2^", h, exponent)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    reduced()
    prize()
    print("CPU seconds", process_time() - start)
