"""Check a JSON interval certificate using exact integer generating functions."""

from collections import Counter
from hashlib import sha256
from math import prod
import json
import sys

from gmpy2 import mpz


ROWS = 5_051_947
THRESHOLD = 35_004
DIGEST = "60b571865c93a9c8bc59dd06fbd23ded8e487009e2362c3abca2dd6d5818efcb"
BITS = 192
DIGIT = (mpz(1) << BITS) - 1


def validate(layout, rows):
    for gate in layout:
        if not gate or any(type(x) is not int for pair in gate for x in pair):
            raise ValueError("Expected integer intervals in each gate")
        gate.sort()
        previous = 0
        for start, length in gate:
            if start < previous or length <= 0 or start + length > rows:
                raise ValueError("Overlapping or invalid interval within a gate")
            previous = start + length


def overlaps(first, second):
    """Yield one length sum for each intersecting half-open interval pair."""
    i = j = 0
    while i < len(first) and j < len(second):
        a, u = first[i]
        b, v = second[j]
        if a < b+v and b < a+u:
            yield u+v
        if a+u <= b+v:
            i += 1
        if b+v <= a+u:
            j += 1


def pack(values, maximum, limit):
    """Encode deficits from the maximum, cutting off terms beyond the tail."""
    data = bytearray(24*(limit+1))
    for value, count in Counter(values).items():
        degree = maximum-value
        if degree <= limit:
            offset = 24*degree
            data[offset:offset+24] = count.to_bytes(24, "little")
    return mpz.from_bytes(data, "little")


def counts(layout, threshold):
    denominator = prod(map(len, layout))
    if denominator > DIGIT:
        raise ValueError("Insufficient digit width for the number of draws")
    maxima = [max(length for _, length in gate) for gate in layout]
    limit = sum(maxima)-threshold
    if limit < 0:
        return denominator, 0, 0, 0
    mask = (mpz(1) << (BITS*(limit+1))) - 1
    factors = [pack((a for _, a in gate), peak, limit)
               for gate, peak in zip(layout, maxima)]
    suffix = [mpz(1)]*(len(layout)+1)
    for i in reversed(range(len(layout))):
        suffix[i] = factors[i]*suffix[i+1] & mask

    # A repunit turns each coefficient into its cumulative sum. Every
    # individual digit before the outer pair sum is at most the denominator.
    prefix = mask // DIGIT
    cumulative = prefix*suffix[0] & mask
    tail = int(cumulative >> (BITS*limit))
    next_tail = int((cumulative >> (BITS*(limit-1))) & DIGIT) if limit else 0
    penalty = 0
    for i, gate in enumerate(layout):
        left = prefix
        for j in range(i+1, len(layout)):
            pairs = pack(overlaps(gate, layout[j]), maxima[i]+maxima[j], limit)
            others = left*suffix[j+1] & mask
            penalty += int(((pairs*others) >> (BITS*limit)) & DIGIT)
            left = left*factors[j] & mask
        prefix = prefix*factors[i] & mask
    return denominator, tail, next_tail, penalty


def main():
    layout = json.load(sys.stdin)
    if len(layout) != 16:
        raise ValueError("Expected 16 gates")
    validate(layout, ROWS)
    histograms = [sorted(Counter(a for _, a in gate).items()) for gate in layout]
    encoded = json.dumps(histograms, separators=(",", ":")).encode()
    if sha256(encoded).hexdigest() != DIGEST:
        raise ValueError("Unexpected gate histograms")
    denominator, tail, next_tail, penalty = counts(layout, THRESHOLD)
    print("Denominator", denominator)
    print("S >= 35005", next_tail)
    print("S >= 35004", tail)
    print("Subtracted overlap count", penalty)
    print("Disjoint lower count", tail-penalty)
    if not next_tail*10**10 <= denominator < (tail-penalty)*10**10:
        raise ValueError("The two adjacent stock thresholds are not certified")


if __name__ == "__main__":
    main()
