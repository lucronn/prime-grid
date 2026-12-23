"""Exact GFN mask operation counts and strided-block controls, no device needed."""

from fractions import Fraction
from itertools import combinations
from math import gcd, prod

from structure import primes_through


STEP = 1 << 24
WIDTH = 8192
START = 1 << 48
STOP = 5 << 57
PRIMES = primes_through(WIDTH)[1:]
ALL = prod(PRIMES)
WHEELS = ((3, 5, 7), (3, 5, 17, 257), (3, 5, 7, 11, 13), (3, 5, 7, 11, 13, 17))


def parts(p):
    return (WIDTH+8*p-1)//(8*p)


def divisible(start, stop, modulus):
    """Count k in [start, stop) where modulus divides 1 + STEP*k."""
    residue = pow(-STEP, -1, modulus)
    return (stop-1-residue)//modulus-(start-1-residue)//modulus


def operations(start, stop, factors, remaining):
    hits = 0
    for size in range(len(factors)+1):
        for subset in combinations(factors, size):
            d = prod(subset)
            hits += (-1)**size*sum(divisible(start, stop, p*d) for p in remaining)
    return hits


def block(first, step, length, remaining):
    """Replay the split origins after changing the stride, including a final short block."""
    struck = bytearray(length)
    hits = 0
    for p in remaining:
        inverse = pow(step, -1, p)
        origin = pow(-STEP, -1, p)*inverse % p
        base = (first % p)*inverse % p
        count = parts(p)
        for i in range(count):
            split = origin+i*p
            assert split < WIDTH and inverse < WIDTH
            begin = split+(p if base > origin else 0)-base
            js = range(begin, length, count*p)
            assert len(js) <= 8
            hits += len(js)
            for j in js:
                struck[j] = 1
    direct = bytearray(gcd(1+STEP*(first+j*step), ALL) != 1 for j in range(length))
    assert struck == direct
    return length-sum(struck), hits


def study(factors):
    wheel = prod(factors)
    remaining = [p for p in PRIMES if p not in factors]
    size = prod(p-1 for p in factors)
    offsets = [a for a in range(wheel) if gcd(1+STEP*a, wheel) == 1]
    assert len(offsets) == size
    span = WIDTH*wheel
    whole, tail = divmod(STOP-START, span)
    assert tail >= wheel and span < 1 << 31
    blocks = (whole+1)*size
    old_rows, rows = sum(map(parts, PRIMES)), sum(map(parts, remaining))
    assert old_rows == 2696 and len(PRIMES) == 1027
    visits = blocks*rows
    old_visits = (STOP-START)//WIDTH*old_rows
    phase_rows = Fraction(size*rows, wheel*old_rows)
    phase_or = Fraction(size, wheel)*sum(Fraction(1, p) for p in remaining)
    old_phase = sum(Fraction(1, p) for p in PRIMES)
    hits = operations(START, STOP, factors, remaining)
    old_hits = operations(START, STOP, (), PRIMES)
    assert abs(hits-phase_or*(STOP-START)) < (1 << len(factors))*len(remaining)
    assert abs(old_hits-old_phase*(STOP-START)) < len(PRIMES)
    assert abs(Fraction(visits, old_visits)-phase_rows) < Fraction(1, 10**8)
    assert 2*visits < old_visits and 2*hits < old_hits

    samples = []
    for start, a, length in ((START, offsets[0], WIDTH),
                             (START+span+37, offsets[size//2], WIDTH),
                             (STOP-tail, offsets[-1], WIDTH)):
        first = start+(a-start) % wheel
        length = min(length, 1+(STOP-1-first)//wheel)
        assert length > 0 and first+(length-1)*wheel < STOP
        samples.append(block(first, wheel, length, remaining))
    # A partial interval small enough for a separate exact count by explicit row flags.
    lo, hi = START+37, START+37+1031
    tiny = sum(sum((1+STEP*k) % p == 0 for p in remaining)
               for k in range(lo, hi) if gcd(1+STEP*k, wheel) == 1)
    assert tiny == operations(lo, hi, factors, remaining)
    print("Wheel, offsets, rows, tail, samples", wheel, size, rows, tail, samples)
    print("Visits, old, phase ratio, measured-count ratio",
          visits, old_visits, float(phase_rows), visits/old_visits)
    print("ORs, old, phase ratio, exact-count ratio",
          hits, old_hits, float(phase_or/old_phase), hits/old_hits)
    required = Fraction(125_907_976, 1000)/1000 / Fraction(1_953_682, 1000)
    print("Required fractions of screen given visits or OR scaling",
          float(required/(1-Fraction(visits, old_visits))),
          float(required/(1-Fraction(hits, old_hits))))


if __name__ == "__main__":
    for factors in WHEELS:
        study(factors)
