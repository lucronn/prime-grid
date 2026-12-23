"""Uniform row survival certificate for the full 46-to-wider shift-four interval."""

from contextlib import redirect_stdout
from hashlib import sha256
from math import prod
from random import Random

from flint import arb, ctx, fmpz
import gmpy2 as mp
import numpy as np

import gfn_progression_gram as gram
from gfn_progression_t4 import axes
from gfn_shift_four import grid


SIZE = 16_384
STOP = 13 << 56
SEED = 202612212915
LOWER = ("1.062268191059", ".09674630136322", ".00760143881745", ".00878699945115")


def positions():
    rng = Random(SEED)
    wheel = gram.wheel()
    bands = [1 << j for j in range(22, 60)]
    turns = [(b, (b+gram.PERIOD-1)//gram.PERIOD) for b in bands]
    factor = min(b//count for b, count in turns)
    assert all((count-1)*gram.PERIOD < b <= count*gram.PERIOD and
               0 < count*factor <= b for b, count in turns)
    assert len(wheel) == len(set(wheel)) == gram.ALLOWED
    assert bands[-1] < STOP < 2*bands[-1]
    kept = []
    for tries in range(1, 400_001):
        base, count = rng.choice(turns)
        residue = rng.choice(wheel)
        k = base+(residue-base) % gram.PERIOD+gram.PERIOD*rng.randrange(count)
        if k >= min(2*base, STOP) or rng.randrange(k) >= factor*count:
            continue
        q = (k << 24)+1
        if fmpz(q).is_prime():
            assert mp.is_prime(q)
            kept.append(k)
            if len(kept) == SIZE:
                break
    assert len(kept) == SIZE
    ks = np.asarray(kept, dtype="<u8")
    assert sha256(ks).hexdigest() == "8c28d817af85ab6bd7b9cc675a6b6b94d19b982bad51fe07ce7ade57c2182623"
    print("Factor, proposals, retained, distinct, k digest", factor, tries, SIZE,
          len(set(kept)), sha256(ks).hexdigest())
    return ks


def extrema(ks):
    with redirect_stdout(None):
        left, right = axes()
    assert grid.digest(left[0]) == "c98cbd4f9399fef0f03897715e61960b2a0b8e19a1595a6b38704109ad450067"
    assert grid.digest(right[0]) == "e7f94c6abccefc732f30178f96856263cd828d8bf22699f39e92eee942f4a9d9"
    assert len(left[0]) == len(right[0]) == 2400
    masks = {2: 0}

    def vectors(axis, initial):
        words = []
        for value, factors in zip(*axis, strict=True):
            assert value == prod(factors)
            word = initial
            for p in factors:
                if p not in masks:
                    masks[p] = gram.negatives(p, ks)
                word ^= masks[p]
            words.append(mp.mpz(word))
        return words

    lhs = vectors(left, gram.packed(ks & 1))
    rhs = vectors(right, 0)
    # Pack each entire axis once, then count mismatches by GMP Hamming distance.
    distances = np.empty((len(lhs), len(rhs)), dtype="<u2")
    for i, word in enumerate(lhs):
        distances[i] = [mp.hamdist(word, other) for other in rhs]
    worst = np.unravel_index(distances.argmax(), distances.shape)
    best = np.unravel_index(distances.argmin(), distances.shape)
    assert sha256(distances).hexdigest() == "f9e8f841a701d3d5aee524615b54297beaaf4f5232d569a4cbc7b8bc3948815c"
    assert distances[worst] == 8525
    print("Best, worst, ties, row-major distances digest", int(distances[best]),
          int(distances[worst]), int((distances == distances[worst]).sum()),
          sha256(distances).hexdigest())
    for i, j in (best, worst, (0, 2399), (2399, 0)):
        value = left[0][i]*right[0][j]
        direct = sum(mp.jacobi(value, (k << 24)+1) != 1-2*(k & 1) for k in ks.tolist())
        assert direct == distances[i, j]
        print("Indices, product, direct mismatch", int(i), int(j), value, direct)
    for t in range(SIZE):
        i, j, k = t % 2400, (71*t+37) % 2400, int(ks[t])
        value = left[0][i]*right[0][j]
        assert mp.bit_test(lhs[i] ^ rhs[j], t) == (mp.jacobi(value, (k << 24)+1) != 1-2*(k & 1))
    return int(distances[worst])


def certificate(mismatch):
    empirical = arb(SIZE-mismatch)/SIZE
    margin = (arb(10**9).log()/(2*SIZE)).sqrt()
    mass = sum(map(arb, LOWER))
    bound = (-mass*(empirical-margin)).exp()
    assert empirical > margin and bound < arb(".590")
    print("Sample minimum, error, compatible floor, survival upper",
          *(x.str(16) for x in (empirical, margin, empirical-margin, bound)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all draw and confidence checks")
    with ctx.workprec(224):
        certificate(extrema(positions()))
