"""Find one prime from an exact complement sum with a unique longest term."""

from hashlib import sha256
from math import comb, prod
from random import Random
from time import process_time

import numpy as np
from flint import arb, ctx

from proth_divisor_band import MASK, MASK_DIGEST, RATE, SURVIVORS, WIDTH, factorial_bounds
from proth_divisor_derivative import decode
from proth_divisor_order import family


SCALE = 1 << 80
UNIT = 1 << 124
FULL = (1 << WIDTH) - 1
PREFIX = 6_000_000
LAST = 34_728_356


def scaled_log(value):
    return int((value.log()*SCALE).floor().unique_fmpz())


def signed(weights):
    values = np.zeros(1, dtype=np.int64)
    for a in weights:
        values = np.concatenate((values-a, values, values+a))
    values.sort()
    assert np.all(values[1:] > values[:-1])
    return values


def certificate(weights):
    """Nearest difference of two signed half sums, except the empty pair."""
    assert all(x > 0 for x in weights) and sum(weights) < 1 << 58
    left = signed(weights[:13])
    right = signed(weights[13:])
    gap = 1 << 62
    for start in range(0, len(left), 65536):
        block = left[start:start+65536]
        index = np.searchsorted(right, block)
        for offset in (-1, 0):
            other = right[(index+offset).clip(0, len(right)-1)]
            distance = np.abs(block-other)
            assert not np.any((distance == 0) & (block != 0))
            gap = min(gap, int(distance[distance != 0].min()))
    assert gap == 24_077
    print("Signed gap, total scaled logs:", gap, sum(weights))


def subset_sums(weights):
    values = np.zeros(1, dtype=np.int64)
    for a in weights:
        values = np.concatenate((values, values+a))
    return values


def tables(weights):
    left = subset_sums(weights[:13])
    right = subset_sums(weights[13:])
    labels = right.argsort()
    return left, right[labels], labels


def peak(total, lookup):
    """Return a single label when exactly one summand has maximum size."""
    if total == 0:
        return None
    bits = total.bit_length()-1
    level, excess = divmod(bits, 124)
    if excess:
        return None
    top = (total << 66) >> bits
    target = scaled_log(arb(top)/(1 << 66))
    left, right, labels = lookup
    low = target - 26 - left
    index = np.searchsorted(right, low)
    matched = (index < len(right)) & (right[index.clip(max=len(right)-1)] <= target + (1 << 14) - left)
    row, = np.flatnonzero(matched)
    complement = int(row) + (int(labels[index[row]]) << 13)
    assert complement.bit_count() == level
    return FULL ^ complement


def locate(total, lookup):
    """Return a label from the supplied sum, or None for an empty or unresolved set."""
    label = peak(total, lookup)
    if label is not None:
        return label
    _, pair = decode(total)
    return pair[0] if pair else None


def histogram(mask, last):
    """Read the archived bitmap in blocks of 262,144 labels."""
    counts = np.zeros(WIDTH+1, dtype=np.int64)
    stop = last//8+1
    for start in range(0, stop, 32768):
        block = np.frombuffer(mask[start:min(start+32768, stop)], dtype=np.uint8)
        indices = np.flatnonzero(np.unpackbits(block, bitorder="little")) + 8*start
        levels = WIDTH - np.bitwise_count(indices[indices <= last])
        counts += np.bincount(levels, minlength=WIDTH+1)
    assert mask[last//8] & (1 << (last % 8))
    return counts.tolist()


def success(counts):
    """Disjoint events give one hit by peak or a pair by the q-cubed decoder."""
    n = sum(counts)
    lower, upper = factorial_bounds(n, RATE)
    for k in range(1, 13):
        lower[k] /= comb(n, k)
        upper[k] /= comb(n, k)

    def isolated(required, excluded, last):
        # Odd number of additional labels in the last term gives a lower bound.
        result = 0
        for i in range(last+1):
            weight = comb(excluded, i)
            if i % 2:
                result -= weight*upper[required+i]
            else:
                result += weight*lower[required+i]
        return result

    single = sum(c*isolated(1, sum(counts[d:])-1, 11) for d, c in enumerate(counts) if c)
    pairs = sum(comb(c, 2) for c in counts)
    tied = pairs*isolated(2, n-2, 9)
    print("Population, level counts:", n, counts)
    print("Unique largest, tied pair, combined lower bound:",
          float(single), float(tied), float(single+tied))
    assert single + tied > 1/2


def check_decoder(factors, lookup, mask):
    """Generate labelled test sets from the real mask, with outcomes supplied."""
    rng = Random(24077)

    def draw():
        while True:
            j = rng.randrange(LAST+1)
            if mask[j//8] & (1 << (j % 8)):
                return j

    def term(j):
        return prod(p for i, p in enumerate(factors) if not j & (1 << i))

    outcomes = {"peak": 0, "tied pair": 0, "unresolved tie": 0}
    assert locate(0, lookup) is None
    for size in (1, 2, 3, 4, 8, 16, 64):
        for _ in range(64):
            labels = set()
            while len(labels) < size:
                labels.add(draw())
            value = sum(map(term, labels))
            top = min(labels, key=int.bit_count)
            tied = sum(j.bit_count() == top.bit_count() for j in labels) > 1
            found = locate(value, lookup)
            if not tied:
                assert found == top
                outcomes["peak"] += 1
            elif size == 2:
                assert found in labels
                assert decode(value) == (2, sorted(labels))
                outcomes["tied pair"] += 1
            else:
                assert found is None
                outcomes["unresolved tie"] += 1
    # The full set realizes the largest possible number of lower terms.
    assert locate(prod(p+1 for p in factors), lookup) == 0
    print("Planted trials:", outcomes)


if __name__ == "__main__":
    start = process_time()
    ctx.prec = 160
    factors = family()
    logs = [scaled_log(arb(p)/UNIT) for p in factors]
    certificate(logs)
    mask = MASK.read_bytes()
    assert sha256(mask).hexdigest() == MASK_DIGEST
    for last, count in ((LAST, PREFIX), (67_108_859, SURVIVORS)):
        counts = histogram(mask, last)
        assert sum(counts) == count
        success(counts)
    check_decoder(factors, tables(logs), mask)
    print("Single-process CPU seconds:", round(process_time()-start, 3))
