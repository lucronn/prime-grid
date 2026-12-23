"""A single-witness TF28 block and the Euler-product parity controls."""

from collections import Counter
from fractions import Fraction as Q
from math import ceil, gcd, isqrt, log, log1p

from binary_rank import timed
from cf_sieve import prime_quotients
from cycle_bit import SQUARE_SECONDS
from dyadic import LIMIT, N_BITS, ORDER, SMALL, prove
from dyadic_check import replay
from overlap_check import factor
from primitive import multiply
from probe import YEAR
from reciprocal import checksum, decode_circle
from structure import primes_through
from theta_block import binomial, local_model
from theta_decode import Field


BOUND = 1 << 28
SUPPLY = 7_766_338


def budget():
    counts, sums = prime_quotients(28)
    assert (counts[BOUND], sums[BOUND]) == (14_630_843, 1_906_816_620_981_654)
    assert BOUND < ORDER and (N_BITS+28)*3010299956639812 < 100_000_008*10**16
    low = Q(17_810_724*28, 10**7*(N_BITS+28))
    high = Q(17_810_724*28, 10**7*N_BITS)
    independent = binomial(SUPPLY, 2, low)
    adjusted = local_model(SUPPLY, 2, low, high)
    risk = SUPPLY*8*(Q(1, BOUND**2)+Q(1, 30*BOUND))
    assert adjusted-risk > Q(55, 100)
    print("p range, mean, independent, adjusted, square risk, lower model",
          float(low), float(high), float(low*SUPPLY), independent,
          float(adjusted), float(risk), float(adjusted-risk))
    for width in (Q(1, 4), Q(1, 2), 1):
        mixture = sum(binomial(SUPPLY, 2, low*(1+sign*width)) for sign in (-1, 1))/2
        print("common half-width, through capacity", float(width), mixture)
    trials = ceil(log(0.5)/log1p(-float(low)))
    products = N_BITS-2+6*BOUND.bit_length()+4
    print("median trials and products", trials, products)
    for ratio in (1, 2, 3):
        cost = products*SQUARE_SECONDS*ratio
        remaining = (YEAR-75)*86400-2*cost
        print("ratio, path days, selection seconds, median years", ratio,
              float(cost/86400), float(remaining), float((trials+1)*cost/(YEAR*86400)))


def euler(length):
    """Truncate after each factor, retaining exponents 0 through length-1."""
    mask = (1 << length)-1
    result = 1
    for j in range(1, length):
        result ^= (result << j) & mask
    return result


def stretch(poly, step, length):
    result = 0
    while poly:
        bit = poly & -poly
        exponent = step*(bit.bit_length()-1)
        if exponent >= length:
            break
        result |= 1 << exponent
        poly ^= bit
    return result


def seventh(length):
    base = euler(length)
    product = multiply(base, stretch(base, 2, length))
    return multiply(product, stretch(base, 4, length)) & ((1 << length)-1)


def norm_series(length, primitive):
    """Positive x²+6y² = 24j+7. Choose positive x coprime to six and odd y."""
    end = 24*(length-1)+7
    flags = bytearray(length)
    for y in range(1, isqrt(end//6)+1, 2):
        offset = 6*y*y
        for x in range(1, isqrt(end-offset)+1, 2):
            if x % 3 and (not primitive or gcd(x, y) == 1):
                flags[(x*x+offset-7)//24] ^= 1
    return flags


def divisor_series(length):
    """Independent count of divisors below the square root in this progression."""
    end = 24*(length-1)+7
    flags = bytearray(length)
    for d in range(1, isqrt(end)+1, 2):
        if d % 3 == 0:
            continue
        start = (d*d-7)//24+1
        first = start+(-7*pow(24, -1, d)-start) % d
        for j in range(first, length, d):
            flags[j] ^= 1
    return flags


def census():
    length = 1 << 16
    series = seventh(length)
    ordinary = norm_series(length, False)
    primitive = norm_series(length, True)
    assert divisor_series(length) == ordinary
    primes = primes_through(isqrt(24*length))
    for j in range(length):
        assert series >> j & 1 == ordinary[j]
        assert primitive[j] == (len(factor(24*j+7, primes)) == 1)
    assert sum(ordinary[:4097]) == 1397
    shorter = length//4
    sparse = 0
    for v in range(-isqrt(shorter), isqrt(shorter)+1):
        degree = 8*v*v+3*v
        if degree < shorter:
            sparse ^= 1 << degree
    dissected = multiply(euler(shorter), sparse)
    assert all((dissected >> j & 1) == ordinary[4*j+1] for j in range(shorter))
    print("coefficients, ordinary, primitive, first dissection",
          length, sum(ordinary), sum(primitive), shorter)


def compare():
    field = Field(12)
    z = field.generator(65)
    times, tests, hits, totals = (Counter() for _ in range(4))
    seen = set()
    with timed(times, "common"):
        primes = primes_through(97)
    for n in SMALL[::2]:
        with timed(times, "common"):
            pool = []
            for k in range(1, LIMIT+1, 3):
                value = (k << n)-1
                if value in seen:
                    continue
                seen.add(value)
                if all(value % p for p in primes if p <= LIMIT):
                    pool.append(k)
        with timed(times, "TF97"):
            deeper = [k for k in pool if all(((k << n)-1) % p for p in primes if p > LIMIT)]
        length = ((LIMIT << n)-8)//24+1
        with timed(times, "Euler"):
            series = seventh(length)
            ordinary = [k for k in pool if series >> (((k << n)-8)//24) & 1]
        with timed(times, "primitive"):
            flags = norm_series(length, True)
            primitive = [k for k in pool if flags[((k << n)-8)//24]]
        for name, selected in (("uniform", pool), ("TF97", deeper),
                               ("Euler", ordinary), ("primitive", primitive)):
            with timed(times, name):
                positives = [k for k in selected if prove(n, k)]
                assert all(replay(n, k) for k in positives)
            assert positives == primitive
            tests[name] += len(selected)
            hits[name] += len(positives)
        values = [checksum(field, z, (k-1 for k in keys))
                  for keys in (ordinary, primitive, positives)]
        assert values[1] == values[2]
        if ordinary == primitive:
            assert values[0] == values[1]
        proposal = decode_circle(field, z, 65, values[0])
        if len(ordinary) <= 2:
            assert proposal == tuple(k-1 for k in ordinary)
        totals["over capacity"] += len(ordinary) > 2
        totals["first successful"] += bool(proposal and proposal[0]+1 in primitive)
        totals["extra ordinary"] += len(ordinary)-len(primitive)
    print("distinct, extraction controls", len(seen), dict(totals))
    for name in tests:
        seconds = times["common"]+times[name]
        lift = hits[name]*tests["uniform"]/(hits["uniform"]*tests[name])
        print(name, "tests, primes, lift, seconds", tests[name], hits[name], lift, seconds)


if __name__ == "__main__":
    budget()
    census()
    compare()
