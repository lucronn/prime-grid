"""Lower bounds for separate powered rational seeds and product assembly."""
from collections import Counter, defaultdict
from hashlib import sha256
from math import gcd, prod
from struct import pack

from gfn_progression_t4 import axes
from structure import primes_through

HEIGHT = 1878
DIGESTS = ("c98cbd4f9399fef0f03897715e61960b2a0b8e19a1595a6b38704109ad450067",
           "e7f94c6abccefc732f30178f96856263cd828d8bf22699f39e92eee942f4a9d9")
PRIMES = tuple(p for p in primes_through(2017) if p != 3)
INDEX = {p: i for i, p in enumerate(PRIMES)}


def parity(row):
    word = 0
    for p in row:
        word ^= 1 << INDEX[p]
    return word


def rank(factors, reverse=False):
    """Eliminate valuation differences modulo two, changing origin for the replay."""
    base = parity(factors[0])
    basis = {}
    last = 0
    for i, row in enumerate(factors):
        v = parity(row) ^ base
        while v:
            j = v.bit_length()-1
            if j not in basis:
                basis[j] = v
                last = i
                break
            v ^= basis[j]
    if not reverse:
        assert rank(factors[::-1], True)[0] == len(basis)
    return len(basis), last


def squares(p):
    count = 23
    while p*p < 1 << 87:
        p *= p
        count -= 1
    return count


def short_dimensions(values, factors):
    """Bound the prime support of simultaneously short scaled labels, for all scales."""
    buckets = defaultdict(int)
    maximum = max(values)
    for n, row in zip(values, factors, strict=True):
        p = row[-1]
        if not 500 <= p <= HEIGHT:
            continue
        assert p*p > maximum
        bit = 1 << INDEX[p]
        for k in range(1, HEIGHT//p + 1):
            if n % (p*k):
                continue
            d = n//(p*k)
            for m in range(1, HEIGHT+1):
                if gcd(m, k) == 1:
                    buckets[d*m] |= bit
    # Outside the buckets with many large prime factors, price every small
    # prime and allow four extra large primes for numerator and denominator.
    small = sum(p < 500 for p in PRIMES)
    assert small == 94 and 500**2 > HEIGHT and 500**4 > HEIGHT*maximum
    candidates = [b for b, support in buckets.items() if support.bit_count() >= 85]
    sizes = []
    for b in candidates:
        support = {p for p in PRIMES if b % p == 0}
        for n, row in zip(values, factors, strict=True):
            d = gcd(b, n)
            if max(n//d, b//d) <= HEIGHT:
                support.update(p for p in row if (n//d) % p == 0)
        sizes.append(len(support))
    assert 2*3*5*7*11 > HEIGHT
    bound = max(small+4+84, max(sizes)+4)
    print("Exceptional denominators, largest support, bound", len(candidates), max(sizes), bound)
    return bound


def main():
    tables = axes()
    assert HEIGHT**8 < 1 << 87 < (HEIGHT+1)**8
    assert len(PRIMES) == 305 and min(p for p in PRIMES if p >= 500)**2 > 247389
    bounds = []
    for i, (values, factors) in enumerate(tables):
        assert sha256(pack("<2400Q", *values)).hexdigest() == DIGESTS[i]
        assert len(set(values)) == 2400 and all(prod(t) == v for v, t in zip(values, factors, strict=True))
        assert all(v//(v & -v) > HEIGHT for v in values)
        measured = rank(factors)
        assert measured == ((255, 955), (305, 1488))[i]
        print("Difference rank, last pivot", measured)
        bounds.append(short_dimensions(values, factors))
    assert 16*min(tables[0][0])*min(tables[1][0]) > HEIGHT**2
    histogram = Counter(min(20, squares(p)) for p in PRIMES)
    assert histogram == {17: 1, 18: 1, 19: 11, 20: 292}
    remaining = sum(cost*count for cost, count in histogram.items())
    ordinary = 4800 + remaining
    scaled = ordinary - 1 - max(bounds)
    assert (ordinary, scaled) == (10884, 10701)
    print("Ladder residual and bounds", remaining, ordinary, scaled)
    for floor in (ordinary, scaled):
        print("Calls, ceiling saving %, deficit at 1% overhead in T4-years",
              floor, round(100*(1-floor/15364), 6),
              round(94196.276444-93490.705158-2322.592627659868*(1-floor/15364), 6))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all arithmetic checks")
    main()
