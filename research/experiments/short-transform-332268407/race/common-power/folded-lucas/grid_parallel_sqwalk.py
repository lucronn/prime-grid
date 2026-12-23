"""Predict repeated divisibility from two consecutive positions and an order index."""
from collections import defaultdict
from math import gcd
from time import process_time

import numpy as np
from flint import ctx, fmpz

from grid_companion_powers import LAST as PIXEL_END
from grid_parallel_sqprimitive import LAST, LOWER
from grid_parallel_sqprune import TOP
from grid_parallel_sqreplicate import scan
from grid_parallel_sqselect import select, survivor_flags

SCALE = 1 << 64
MID = LAST//2


def offset(vector):
    d, k = vector
    return LOWER*d - SCALE*k


def admissible(first, second):
    """Both forward moves fit in the strip, on opposite sides of the slope."""
    if min(first[0], second[0]) <= 0:
        return False
    a, b = sorted((offset(first), offset(second)))
    return -SCALE < a < 0 < b < SCALE and b-a >= SCALE


def recover(p, index, first, second):
    """Complete the observed gap to a basis with determinant ±index."""
    a = 81*pow(16, -1, p) % p
    b = pow(256, -1, p)
    assert pow(a, index, p) == pow(b, index, p) == 1
    for q, _ in fmpz(index).factor():
        smaller = index//int(q)
        assert pow(a, smaller, p) != 1 or pow(b, smaller, p) != 1

    def kernel(x, y):
        return pow(a, x, p)*pow(b, y, p) % p == 1

    d = second-first
    k = (LOWER*second)//SCALE - (LOWER*first)//SCALE
    assert d > 0 and kernel(d, k)
    phase = offset((d, k))
    sign = 1 if phase > 0 else -1
    common = gcd(d, k)
    assert index % common == 0
    stride = d//common
    x0 = (-sign*(index//common)*pow(k//common, -1, stride)) % stride
    for x in range(x0, d, stride):
        y = (k*x+sign*index)//d
        if kernel(x, y):
            break
    else:
        raise ValueError("Gap has no basis completion")
    assert d*y-k*x == sign*index
    # The observed gap may itself be the sum of the two primitive moves.
    if admissible((x, y), (d-x, k-y)):
        pair = (x, y), (d-x, k-y)
    else:
        # Add multiples of the gap to put the opposite offset in a strip
        # of width |phase| at the far edge of the unit interval.
        step = abs(phase)
        j = (step-SCALE-sign*offset((x, y)))//step
        pair = (d, k), (x+j*d, y+j*k)
    if not admissible(*pair):
        raise ValueError("Uncertified gap pair")
    return sorted(pair, key=offset)


def walk(first, pair):
    """All later positions use only comparisons and additions after setup."""
    down, up = pair
    loss, gain = -offset(down), offset(up)
    phase = first*LOWER % SCALE
    r = first
    while r <= LAST:
        yield r
        if phase < SCALE-gain:
            r += up[0]
            phase += gain
        elif phase >= loss:
            r += down[0]
            phase -= loss
        else:
            r += up[0]+down[0]
            phase += gain-loss
        assert 0 <= phase < SCALE


def replay():
    flags = survivor_flags()
    chosen = select(flags, TOP, PIXEL_END)
    # Expose only the first half of the original positions to the seed builder.
    region = np.zeros(LAST, dtype=np.uint8)
    region[:MID] = 1
    first_half = scan(chosen, region)
    training = defaultdict(list)
    for r, p in first_half:
        if len(training[p]) < 2:
            training[p].append(r)
    start = process_time()
    pairs = {p: recover(p, chosen[p][0], *seeds)
             for p, seeds in training.items() if len(seeds) == 2}
    setup = process_time()-start
    start = process_time()
    predicted = {(r, p) for p, pair in pairs.items() for r in walk(training[p][0], pair)}
    elapsed = process_time()-start
    forecast = {(r, p) for r, p in predicted if r > MID}
    # Recover the reference after fixing the forecasts. The scanner checks
    # every position by direct modular substitution, including old exclusions.
    region ^= 1
    target = set(scan(chosen, region))
    assert forecast == {(r, p) for r, p in target if p in pairs}
    assert predicted - forecast == {(r, p) for r, p in first_half if p in pairs}
    actual_open = {r for r, p in target if flags[r-1]}
    predicted_open = {r for r, p in forecast if flags[r-1]}
    print("Primes with two seeds, positions, later hits", len(pairs), len(predicted),
          len(predicted)-2*len(pairs))
    print("Second-half predicted, total, extras, open predicted, open total",
          len(forecast), len(target), len(forecast-target), len(predicted_open), len(actual_open))
    print("Setup and walk CPU seconds", round(setup, 5), round(elapsed, 5))
    best = 355_101_793
    print("Example seeds, index, pair", training[best], chosen[best][0], pairs[best])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertion checks")
    ctx.threads = 1
    ctx.prec = 144
    replay()
