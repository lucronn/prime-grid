"""Check a binary Lucas readout and overlapping one-bit queries on a saved census."""

from functools import cache, reduce
from math import exp, fsum, prod
from operator import xor

import numpy as np
from flint import ctx, fmpz, fq_default_ctx

from grid_census import range_data, schedule


@cache
def generator(p):
    return fq_default_ctx(2, p).gen()


def field_bit(first, last, p):
    """Keep the window product reduced in this field's exponent group."""
    order = (1 << p) - 1
    power = 1
    trace = 4
    for j in range(last - 1):
        if j >= first - 2:
            power = power * trace % order
        trace = (trace * trace - 2) % order
    y = generator(p) ** power
    # Raising to order - 1 supplies the inverse at nonzero points and zero at zero.
    bit = 1 + (1 + y) ** (order - 1) + (1 + y.inverse()) ** (order - 1)
    assert bit == 0 or bit == 1
    return int(bit == 1)


def narrow(group):
    while len(group) > 1:
        size = len(group) // 2
        left = group[:size]
        odd = sum(field_bit(left[0], left[-1], p) for p in left) % 2
        group = left if odd else group[size:]
    return group[0]


def controls():
    truth = {p: bool(fmpz(2**p - 1).is_prime()) for p in range(5, 128) if fmpz(p).is_prime()}
    tags = [1, 2, 4, 3, 5, 6]
    checks = batches = found = hidden = 0
    for first in truth:
        for last in truth:
            if not first <= last <= 2 * first - 2:
                continue
            labels = [p for p in truth if first <= p <= last]
            hits = [field_bit(first, last, p) for p in labels]
            assert hits == [truth[p] for p in labels]
            checks += len(hits)
            for offset in range(len(labels)):
                masks = [tags[(k + offset) % len(tags)] for k in range(len(labels))]
                answer = reduce(xor, (m for m, h in zip(masks, hits) if h), 0)
                batches += 1
                if answer:
                    bit = answer & -answer
                    group = [p for p, mask in zip(labels, masks) if mask & bit]
                    assert truth[narrow(group)]
                    found += 1
                elif any(hits):
                    hidden += 1
    print("Field checks, batch controls, located, canceled, empty",
          checks, batches, found, hidden, batches - found - hidden)


def detection(tags, weights):
    """XOR Fourier inversion, grouping candidates with the same mask."""
    count = 1 << max(tags).bit_length()
    def character(b):
        odd = (w for m, w in zip(tags, weights) if (m & b).bit_count() % 2)
        return exp(-2 * fsum(odd))
    return 1 - fsum(character(b) for b in range(count)) / count


def audit(labels, probabilities):
    weights = -0.5 * np.log1p(-2 * probabilities)
    total = float(weights.sum())
    two_bit_limit = 0.75 * (1 - exp(-4 * total / 3))
    print("Total weight and two-bit upper bound", total, two_bit_limit)
    assert two_bit_limit < 0.5
    for cycle in ([1, 2, 4], [1, 2, 4, 8], [1, 2, 4] * 9 + [3, 5, 6]):
        tags = sorted(set(cycle))
        size = len(cycle)
        grouped = [fsum(float(weights[j::size].sum()) for j, m in enumerate(cycle) if m == tag)
                   for tag in tags]
        probability = detection(tags, grouped)
        # Independent probability check by enumerating all group parity vectors.
        even = [(1 + exp(-2 * w)) / 2 for w in grouped]
        cancellation = 0.0
        for vector in range(1 << len(tags)):
            selected = [bool(vector & (1 << j)) for j in range(len(tags))]
            if not reduce(xor, (m for m, take in zip(tags, selected) if take), 0):
                cancellation += prod(1 - e if take else e for e, take in zip(even, selected))
        assert abs(probability + cancellation - 1) < 1e-13
        assert (probability > 0.5) == (len(tags) > 3)
        for_query = range(max(tags).bit_length())
        sizes = [sum(len(labels[j::size]) for j, m in enumerate(cycle) if m >> k & 1)
                 for k in for_query]
        bits = [sum(int(labels[j::size].sum()) for j, m in enumerate(cycle) if m >> k & 1)
                for k in for_query]
        print("Tags, detection, slots, largest group, peak dense TB",
              tags, probability, sum(sizes), max(sizes), max(bits) / 8e12)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    controls()
    inputs = range_data()
    audit(inputs[0], schedule(*inputs))
