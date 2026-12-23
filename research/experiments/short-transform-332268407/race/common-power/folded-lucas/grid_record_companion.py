"""Integer bounds for a common dyadic companion and a small exact minorant check."""
from fractions import Fraction
from itertools import product
from math import isqrt, lcm, prod
from time import process_time

from flint import ctx

from grid_record_extension import LIMIT, survivors
from grid_record_midpoints import D
from grid_record_neighbor import SHIFTED_P, SHIFTED_S, coefficient

LABELS = 316_736
ROOTS = 2*LABELS+1
TOP = 2*LIMIT
BREAK = 1652
FREEZE = TOP//BREAK
DEGREE = 3_315_000
MASS = 129_000
WEIGHT = 3_256_000
FROZEN_BITS = 962_000
MIN_BITS = 7_860_000
ALIGNED = (7, 17, 23, 31, 41, 47, 71, 79, 97, 151, 8849)


def quotient_counts(n):
    """Count odd primes by (2/q), at all arguments floor(n/i)."""
    root = isqrt(n)
    values = [n//i for i in range(1, root+1)]
    values.extend(range(values[-1]-1, 0, -1))
    plus = {x: 2*(x//8)+(x%8 >= 1)+(x%8 >= 7)-1 for x in values}
    minus = {x: (x-1)//2-plus[x] for x in values}
    for p in range(3, root+1, 2):
        a, b = plus[p-1], minus[p-1]
        if plus[p]+minus[p] == a+b:
            continue
        cut = p*p
        left, right, first, second = plus, minus, a, b
        if p % 8 not in (1, 7):
            left, right, first, second = minus, plus, b, a
        for x in values:
            if x < cut:
                break
            y = x//p
            plus[x] -= left[y]-first
            minus[x] -= right[y]-second
    return plus, minus


def freeze():
    flags = bytearray([1])*(FREEZE+1)
    for p in range(2, isqrt(FREEZE)+1):
        if flags[p]:
            flags[p*p::p] = bytes(1+(FREEZE-p*p)//p)
    primes = [q for q in range(7, FREEZE+1, 2) if flags[q] and q%8 in (1, 7)]
    seeds = lcm(*(d*d+4 for d in range(1, 44, 2)))
    bits = seeds.bit_length()+sum(q.bit_length() for q in primes)
    assert bits == 961592 < FROZEN_BITS
    assert all(q in primes and coefficient(q)*D*D % q == 1 for q in ALIGNED)
    assert FREEZE > 2*ROOTS
    print("Frozen cutoff, split primes, seed bits, product bit bound",
          FREEZE, len(primes), seeds.bit_length(), bits)
    return len(primes)


def bounds():
    labels = survivors()
    assert len(labels) == LABELS and 1 << 22 < labels[0] <= labels[-1] < LIMIT
    count = freeze()
    plus, minus = quotient_counts(TOP)
    assert plus[FREEZE] == count
    assert (plus[LIMIT], minus[LIMIT]) == (27196911, 27199932)
    scale = 1 << 40
    mass = weight = 0
    for i in range(2, BREAK):
        high, low = TOP//i, TOP//(i+1)
        upper = (plus[high]-plus[low])*((ROOTS*scale+low)//(low+1))
        mass += upper
        weight += upper*high.bit_length()
    assert LIMIT < 1 << 30
    # Nonsplit primes cost at most 30 in total by dyadic intervals.
    assert mass < (MASS-30)*scale
    assert weight < (WEIGHT-900)*scale
    print("Split prime count and ceilings on split mass and weight", plus[LIMIT],
          (mass+scale-1)//scale, (weight+scale-1)//scale)
    cutoff = DEGREE-30
    assert (cutoff-WEIGHT)**2 > 17*60*cutoff
    assert 17 > 24*Fraction(7, 10) and MASS < 1 << 17
    assert 128*SHIFTED_P < 29*LIMIT
    assert 1+ROOTS*LIMIT+SHIFTED_P < 1 << 50
    assert MIN_BITS-FROZEN_BITS-2*MASS-2 > 2*DEGREE+50
    limit = SHIFTED_P+(SHIFTED_S-1)//2
    assert limit == 166096405 and SHIFTED_S+42000000 <= limit
    for size in (MIN_BITS, 42000000):
        print("v bit limit, largest j, log2 lower count",
              size, limit-size, size-FROZEN_BITS-2*MASS-2)


def small_check():
    """Evaluate the minorant on every Boolean vector and on a short CRT interval."""
    primes = (3, 5, 7, 11)
    bad = ((0,), (0, 1), (1, 4), (0,))
    prob = [Fraction(len(row), q) for q, row in zip(primes, bad, strict=True)]
    rows = range(3)
    family = [tuple(i for i in rows if mask >> i & 1) for mask in range(8)
              if sum(primes[i].bit_length() for i in rows if mask >> i & 1) <= 5]

    def value(bits):
        return sum(prod((prob[i]-bits[i])/(1-prob[i]) for i in subset)
                   for subset in family)

    zero = value((0, 0, 0, 0))
    expected = square = 0
    table = {}
    for bits in product((0, 1), repeat=4):
        mass = prod(p if x else 1-p for p, x in zip(prob, bits, strict=True))
        u = value(bits)
        square += mass*u*u
        entry = (1-sum(bits))*(u/zero)**2
        assert entry <= (not any(bits))
        table[bits] = entry
        expected += mass*entry
    assert square == zero
    for length in (382, prod(primes)):
        total = 0
        for n in range(1, length+1):
            bits = tuple(n % q in row for q, row in zip(primes, bad, strict=True))
            total += table[bits]
        if length == prod(primes):
            assert total == length*expected
        else:
            assert abs(total-length*expected) <= (1+sum(map(len, bad)))*2**10


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    small_check()
    bounds()
    print("CPU seconds", round(process_time()-start, 3))
