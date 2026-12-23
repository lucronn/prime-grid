"""Ordinary divisor sums with a subset mask and a 26-bit single-hit decoder."""
from collections import Counter
from itertools import combinations
from math import gcd, prod

import numpy as np
from flint import ctx

from grid_octic import COUNT, FIRST, R, STEP, value
from grid_octic_layers import load_mask
from grid_octic_row import controls, divisors, valuation
from grid_octic_weighted import scan, sign


def sums(ds, group, k):
    """Use only divisibility within the list to construct the three integer sums."""
    base = shifted = slope = 0
    z = 1+(1 << (k-1))
    for d in ds:
        g = gcd(group, d)
        order = valuation(sum(g % a == 0 for a in ds))
        term = sign(d)*d
        base += term
        shifted += term*z**order
        slope += term*order
    return base, shifted, slope


def decode(triple, k, bits):
    base, shifted, slope = triple
    b = valuation(abs(base))
    m = b-valuation(abs(shifted))
    numerator = -(slope << k)
    assert numerator % (1 << b) == 0
    modulus = 1 << bits
    return m, ((numerator >> b)*pow(base >> b, -1, modulus)) % modulus


def direct():
    # No provided divisors or primality flags for the inputs to the calculation.
    for t in (4, -24, 32):
        n = value(t)
        k = valuation(n-1)
        ds = scan(n)
        count, parity = decode(sums(ds, n, k), k, 1)
        assert count == parity == int(len(ds) == 2)
        print("Scanned input, divisors, count", t, len(ds), count)


def masked():
    for table, _, k in controls():
        r = (k-3)//3
        components = sum((row[0] for row in table.values()), Counter())
        ds = divisors(components)
        ordinary = prod(sum((sign(p)*p)**j for j in range(e+1)) for p, e in components.items())
        proper = [sum((sign(p)*p)**j for j in range(e+1))
                  for p, e in components.items() if valuation(p-1) != k]
        bits = min(r-2, k-max(valuation(abs(x)) for x in proper))
        assert bits >= 1
        tested = 0
        for length in range(len(table)+1):
            for selected in combinations(table, length):
                group = prod(value(v << r) for v in selected)
                hits = [v for v in selected if table[v][1]]
                triple = sums(ds, group, k)
                assert triple[0] == ordinary
                count, ratio = decode(triple, k, bits)
                assert count == len(hits)
                modulus = 1 << bits
                assert ratio == sum(pow(v, -3, modulus) for v in hits) % modulus
                if count == 1 and bits >= 26:
                    assert pow(ratio, pow(-3, -1, 1 << 24), 1 << 26) == hits[0]
                tested += 1
        print("R, fixed list size, masks, normalized bits", r, len(ds), tested, bits)


def power26(x, exponent):
    """Vector multiplication stays below 2^52. Inputs must be positive and odd."""
    mask = (1 << 26)-1
    base = x & mask
    result = np.ones_like(base)
    while exponent:
        if exponent & 1:
            result = result*base & mask
        base = base*base & mask
        exponent >>= 1
    return result


def decoder_check():
    mask = load_mask()
    shift = 1 << 24
    collisions = np.flatnonzero(mask[:-shift] & mask[shift:])
    assert len(collisions) == 429_508
    v = FIRST+STEP*int(collisions[0])
    w = v+STEP*shift
    assert pow(v, -3, 1 << 25) == pow(w, -3, 1 << 25)
    print("25-bit pairs, first pair, residue", len(collisions), v, w, pow(v, -3, 1 << 25))
    width = 262_144
    inverse_exponent = pow(-3, -1, 1 << 24)
    inverse_step = pow(STEP//2, -1, 1 << 25)
    for start in range(0, COUNT, width):
        indices = start+np.flatnonzero(mask[start:start+width])
        labels = FIRST+STEP*indices
        scores = power26(labels, (1 << 24)-3)
        low = power26(scores, inverse_exponent)
        recovered = ((low-FIRST)//2*inverse_step) % (1 << 25)
        assert np.array_equal(indices, recovered)
    k, h = 3*R+3, 8*R//3+80
    assert k-h-46 > 26 and 1 << 25 > COUNT
    print("Single-hit codes verified, precision bound", mask.sum(), k-h-46)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    direct()
    masked()
    decoder_check()
