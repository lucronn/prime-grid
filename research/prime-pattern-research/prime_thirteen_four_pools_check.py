"""Independent interpolation and exact false-alarm bounds for the 13 pool rows."""

from fractions import Fraction
from math import comb, prod
from operator import index

import numpy as np


FIELD = 67
ROWS = 13


def lagrange(t, j):
    """Evaluate the j-th cardinal polynomial for nodes 0, 1, 2, 3."""
    numerator = prod(t-i for i in range(4) if i != j)
    denominator = prod(j-i for i in range(4) if i != j)
    return numerator*pow(denominator, -1, FIELD) % FIELD


def verify(codes, table):
    """Check all symbols without materializing a second full table."""
    if codes.ndim != 1 or codes.dtype != np.uint32:
        raise ValueError("Expected a vector of unsigned 32-bit keys")
    if table.shape != (ROWS, len(codes)) or table.dtype != np.uint8:
        raise ValueError("Expected a byte table with thirteen rows and one column per key")
    if len(codes) and (codes[-1] >= 1 << 24 or np.any(codes[1:] <= codes[:-1])):
        raise ValueError("Expected strictly increasing 24-bit keys")
    weights = np.array([[lagrange(t, j) for j in range(4)] for t in range(ROWS)],
                       dtype=np.uint16)
    # Even before reduction each entry is bounded by 4 * 66 * 63 = 16,632.
    block = 1 << 16
    for start in range(0, len(codes), block):
        keys = codes[start:start+block]
        chunks = np.empty((4, len(keys)), dtype=np.uint16)
        for j in range(4):
            chunks[j] = (keys >> (6*j)) & 63
        expected = weights @ chunks
        expected %= FIELD
        if not np.array_equal(expected, table[:, start:start+block]):
            raise AssertionError(f"Pool labels disagree in block beginning at key index {start}")
    return True


def failure(words, active, threshold, fp: Fraction) -> Fraction:
    """Fill the largest admissible match counts first and price each class once."""
    words, active, threshold = index(words), index(active), index(threshold)
    if not 0 <= active <= words or not 0 <= fp <= 1:
        raise ValueError("Invalid population or false-positive probability")
    false_words = words-active
    four_matches = comb(ROWS, 4)*active**4
    assigned = 0
    total = Fraction(0)
    # At r guaranteed matches, mass[j] / denominator is the probability of
    # exactly j noisy positives among the remaining ROWS-r independent pools.
    mass = [1]
    denominator = 1
    yes, no = fp.numerator, fp.denominator-fp.numerator
    for r in range(ROWS, -1, -1):
        if r <= 3*active:
            capacity = false_words
            if r >= 4:
                capacity = min(capacity, four_matches//comb(r, 4))
            extra = capacity-assigned
            tail = sum(mass[max(0, threshold-r):])
            total += Fraction(extra*tail, denominator)
            assigned = capacity
            if assigned == false_words:
                break
        # Turn one guaranteed match into an independent Bernoulli trial.
        mass = [no*stay + yes*rise for stay, rise in zip(mass+[0], [0]+mass, strict=True)]
        denominator *= fp.denominator
    return min(Fraction(1), total)
