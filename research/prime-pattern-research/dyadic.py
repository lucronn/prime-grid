"""Corrected inverse pairs, norm-one extraction, and proof costs for Hk-1."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from math import ceil, gcd, isqrt, log, log1p

from binary_rank import lucas_trace, timed
from character import jacobi
from cycle_bit import SQUARE_SECONDS
from probe import YEAR
from reciprocal import checksum, decode_circle
from structure import primes_through
from theta_block import binomial, local_model
from theta_decode import Field


N_BITS = 332_192_807
B = 1 << 27
ORDINARY = 8_054_743
SPECIAL = 1 << 24
ORDER = 2**28+1
SMALL = range(9, 17)
LIMIT = 64
BASES = primes_through(257)[1:]


def budget():
    # H-1 > (1-2^-10)H > 10^(n log10(2) - .01).
    assert 3010299956639811*N_BITS > (99_999_999*100+1)*10**14
    assert 3010299956639812*(N_BITS+27) < 100_000_008*10**16
    assert 31*10_715_897 == N_BITS
    assert all((N_BITS+24) % p for p in primes_through(isqrt(N_BITS+24)))
    low = Q(17_810_724*27, 10**7*(N_BITS+27))
    high = Q(17_810_724*27, 10**7*N_BITS)
    adjusted = local_model(ORDINARY, 2, low, high)
    independent = binomial(ORDINARY, 2, low)
    assert Q(55, 100) < adjusted < independent
    print("p range, mean, independent, adjusted", float(low), float(high),
          float(low*ORDINARY), independent, float(adjusted))
    for width in (Q(1, 4), Q(1, 2), 1):
        mixture = sum(binomial(ORDINARY, 2, low*(1+s*width)) for s in (-1, 1))/2
        print("common half-width and mixture", float(width), mixture)
    trials = ceil(log(0.5)/log1p(-float(low)))
    # Include short ladders, allowing up to six modular products per bit.
    products = N_BITS-2+6*B.bit_length()+4
    proof = products*SQUARE_SECONDS
    print("median trials, products per path", trials, products)
    for ratio in (1, 2, 3):
        cost = proof*ratio
        remaining = (YEAR-75)*86400
        print("ratio, path days, masked and unmasked seconds, median years",
              ratio, float(cost/86400), float(remaining-2*cost),
              float(remaining-3*cost), float((trials+1)*cost/(YEAR*86400)))


def parameter(value):
    """Choose the least negative odd prime, stopping at any factor."""
    for q in BASES:
        sign = jacobi(q, value)
        if sign == 0:
            return None
        if sign == -1:
            return 2*q-2
    raise ArithmeticError("Outside the measured witness coverage")


def prove(n, k):
    if n < 3 or not 0 < k < (1 << n)-1:
        raise ValueError("Outside the Lucas size bound")
    value = (k << n)-1
    p = parameter(value)
    if p is None:
        return False
    trace = lucas_trace(p, k, value)
    for _ in range(n-2):
        trace = (trace*trace-2) % value
    return trace == 0


def low_counts(n, limit, mask=None):
    """Literal finite table. This enumerates 2^(n-2) pairs on tiny inputs."""
    size = 1 << (n-2)
    counts = [0]*(limit+1)
    for i in range(size):
        d = 1+4*i
        j = i*pow(d, -1, size) % size or size
        carry = (d*j-i) >> (n-2)
        if carry <= limit and (mask is None or carry in mask):
            counts[carry] += gcd(d, 4*j-1) == 1
    return counts


def corrections(n, limit):
    """Count missing unitary pairs without constructing the large operands."""
    counts = [0, 0]+[1]*(limit-1)
    for d in range(3, limit, 2):
        offset, residue = divmod(pow(2, -n, d*d), d)
        for s in range(1, (limit-residue)//d+1):
            counts[residue+s*d] += gcd(s-offset, d) == 1
    return counts


def scalar(field, z, counts, correction):
    """Horner evaluation with weight z^(k-1)."""
    value = 0
    for k in range(len(counts)-1, 0, -1):
        value = field.mul(z, value) ^ ((counts[k]+correction[k]) & 1)
    return value


def recover(field, z, order, value, allowed, special=None):
    """Try both statuses of a single exceptional multiplier when present."""
    values = [value]
    if special is not None:
        values.append(value ^ field.power(z, special-1))
    results = set()
    for branch in values:
        indices = decode_circle(field, z, order, branch)
        if indices is None:
            continue
        ordinary = tuple(i+1 for i in indices if i+1 != special)
        if all(k in allowed for k in ordinary):
            results.add(ordinary)
    return results


def decoder_controls():
    field = Field(56)
    z = field.generator(ORDER)
    boundary = (1, 2, SPECIAL, B//2, B-1, B)
    allowed = set(boundary)-{SPECIAL}
    totals = Counter()
    for size in range(3):
        for support in combinations(boundary, size):
            value = checksum(field, z, (k-1 for k in support))
            assert recover(field, z, ORDER, value, range(1, B+1)) == {support}
            totals["plain"] += 1
        for support in combinations(sorted(allowed), size):
            for status in (0, 1):
                actual = support+(SPECIAL,)*status
                value = checksum(field, z, (k-1 for k in actual))
                proposals = recover(field, z, ORDER, value, allowed, SPECIAL)
                assert support in proposals and len(proposals) <= 2
                totals["exception"] += 1
    for k in (B+1, ORDER, SPECIAL):
        assert not recover(field, z, ORDER, field.power(z, k-1), allowed)
    print("generator, through capacity, rejected", z, dict(totals), 3)


def compare():
    from dyadic_check import replay

    times, tested, hits, counts = (Counter() for _ in range(4))
    seen = set()
    with timed(times, "common"):
        primes = primes_through(97)
    with timed(times, "setup"):
        field = Field(12)
        z = field.generator(65)
    for n in SMALL:
        with timed(times, "common"):
            pool = []
            for k in range(1, LIMIT+1):
                value = (k << n)-1
                if value in seen:
                    continue
                seen.add(value)
                if all(value % p for p in primes if p <= LIMIT):
                    pool.append(k)
        with timed(times, "table"):
            table = low_counts(n, LIMIT, set(pool))
            support = tuple(k for k in pool if (table[k]+(k > 1)) & 1)
        with timed(times, "first"):
            value = checksum(field, z, (k-1 for k in support))
            proposals = recover(field, z, 65, value, pool)
            chosen = next(iter(proposals), ())[:1]
        if len(support) <= 2:
            assert proposals == {support}
        counts["over capacity"] += len(support) > 2
        counts["positive blocks"] += bool(support)
        counts["missed blocks"] += bool(support) and not set(chosen).intersection(support)
        with timed(times, "TF97"):
            deeper = [k for k in pool if all(((k << n)-1) % p for p in primes if p > LIMIT)]
        for name, selected in (("uniform", pool), ("TF97", deeper),
                               ("exact", support), ("first", chosen)):
            with timed(times, name):
                positives = [k for k in selected if prove(n, k)]
                assert all(replay(n, k) for k in positives)
            assert tuple(positives) == tuple(k for k in selected if k in support)
            if name != "first":
                assert tuple(positives) == support
            tested[name] += len(selected)
            hits[name] += len(positives)
    print("unique, blocks, census", len(seen), len(SMALL), dict(counts))
    for name in tested:
        seconds = times["common"]+times[name]
        if name in ("exact", "first"):
            seconds += times["table"]
        if name == "first":
            seconds += times["setup"]
        lift = hits[name]*tested["uniform"]/(hits["uniform"]*tested[name]) if tested[name] else None
        print(name, "tested, primes, missed, lift, seconds", tested[name], hits[name],
              hits["uniform"]-hits[name], lift, seconds)


if __name__ == "__main__":
    budget()
    compare()
    decoder_controls()
