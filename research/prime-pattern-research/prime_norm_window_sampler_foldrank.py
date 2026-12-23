"""Exact prefix contractions on periodic synthetic Boolean panels."""

from time import process_time

import numpy as np
from flint import arb, ctx, nmod_poly

from prime_norm_window_sampler_bulk import START_BITS
from prime_norm_window_sampler_project import CHUNK, LEVEL, rank

# Field basis (1,a) with a*a = 1+a. Use a single coordinate of the evaluation.
TIMES = ((0, 0, 0, 0), (0, 1, 2, 3), (0, 2, 3, 1), (0, 3, 1, 2))
POINT = (2, 3, 2)


def digits():
    """Product evaluation, from the low digit upward."""
    weights = [1]
    for x in POINT:
        square = TIMES[x][x]
        powers = (1, x, square, TIMES[square][x])
        weights = [TIMES[a][b] for a in powers for b in weights]
    return [v & 1 for v in weights]


def bit(d):
    value = 1
    for x in POINT:
        for _ in range(d % 4):
            value = TIMES[value][x]
        d //= 4
    return value & 1


def pack(bits):
    return int.from_bytes(np.packbits(bits, bitorder="little").tobytes(), "little")


def shifted(side, periods, shifts, constant):
    """Generate one timeline, then reuse shifted portions for all prefixes."""
    started = process_time()
    weights = digits()
    active = [d for d in periods if constant or weights[d]]
    size = side*side
    timeline = np.zeros(size+max(shifts), dtype=np.uint8)
    for d in active:
        timeline[::d] ^= 1
    word = pack(timeline)
    mask = (1 << size)-1
    setup = process_time()-started
    answers = []
    prefix = 0
    for delta in shifts:
        prefix ^= word >> delta
        answers.append(prefix & mask)
    return active, answers, setup, process_time()-started


def literal(side, periods, shifts, constant):
    started = process_time()
    answers = []
    prefix = np.zeros(side*side, dtype=np.uint8)
    for delta in shifts:
        for d in periods:
            if constant or bit(d):
                prefix[(-delta) % d::d] ^= 1
        answers.append(pack(prefix))
    return answers, process_time()-started


def check_rank(side, active, shifts, answers):
    """Compare the exact matrix rank to a separate polynomial calculation."""
    x = nmod_poly([0, 1], 2)
    denom = x**0
    for d in active:
        term = x**d+1
        denom = (denom//denom.gcd(term))*term
    assert denom.degree() <= side
    numerator = sum(denom//(x**d+1) for d in active)
    translated = nmod_poly([], 2)
    row_mask = (1 << side)-1
    sizes = []
    for delta, answer in zip(shifts, answers, strict=True):
        translated += x**delta
        prediction = denom.degree()-denom.gcd(numerator*translated).degree()
        measured = rank((answer >> (side*i)) & row_mask for i in range(side))
        assert prediction == measured
        sizes.append(measured)
    return sizes


def experiment():
    assert digits() == [bit(i) for i in range(64)]
    shifts = [i*(1+i*(2+i)) for i in range(12)]
    total = 0
    for side, low, top in ((64, 8, 16), (256, 8, 32), (1024, 16, 64)):
        periods = range(low+1, top, 2)
        results = []
        for constant in (False, True):
            active, answers, setup, elapsed = shifted(side, periods, shifts, constant)
            expected, direct = literal(side, periods, shifts, constant)
            assert answers == expected
            sizes = check_rank(side, active, shifts, answers)
            print("side, unit weights, symbols, active, setup, shared, literal, ranks",
                  side, constant, len(periods), len(active), setup, elapsed, direct, sizes)
            total += side*side*len(shifts)
            results.append(answers)
        assert results[0] != results[1]
    print("prefix bits compared", total)


def certificate():
    two = arb(2)
    assert LEVEL % CHUNK == 0
    degree = (LEVEL//CHUNK)*(2**CHUNK-1)
    collision = degree*two**-64
    density = (1/arb(LEVEL)-arb("1.25506")/(2*(LEVEL-1)))/two.log()
    # Exclude every final prime that collides on any pair of addresses.
    assert (START_BITS+81)//(LEVEL-1) < 8
    assert 7*2**51 < 2**55
    assert density-two**(55-LEVEL) > two**-26
    error = 4*(two**(26-LEVEL)+collision)
    assert error < arb("6.88e-10")
    assert 2*LEVEL < START_BITS//2
    print("projection failure upper, binary and unweighted rank exponents",
          float(error), 2*LEVEL-55, 2*LEVEL-53)


if __name__ == "__main__":
    with ctx.workprec(192):
        certificate()
    experiment()
