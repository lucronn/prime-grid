"""Fixed-cutoff parity, a norm-one decoder, and the one-block cost model."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from math import comb, gcd, isqrt
from time import perf_counter

from binary_rank import label, timed
from cf_sieve import PRIMORIAL
from cycle_bit import WITNESSES
from overlap_check import factor
from primitive import divisors
from probe import DAYS, LO, M, YEAR
from structure import primes_through
from theta_block import RATE, Y, binomial, local_model, support
from theta_decode import Field, baby_steps, logarithms, powers, split_roots


B = (2**25+1)//3
WIDTH = 3*M//4
SMALL = (5, 6, 7, 9, 10, 11, 12, 13, 14)
BLOCKS = (11, 12, 13, 14)


def upper_tau(bits):
    """log2 divisor-count ceiling below 2^bits for bits <= 2m."""
    assert bits <= 2*M < 2**29
    return 29*len(primes_through(2**16)) + bits//16


def budget():
    assert M % 12 == 0 and 3*B == 2**25+1 and B % 3 and B < Y
    assert WIDTH-1-B.bit_length()-PRIMORIAL-1 > 27_572_276
    assert isqrt(B)+1 == 3345
    # Double-small pairs have (D-a)(D-b)=1+hD with 1 <= h < sqrt(D).
    double_bits = M//2+upper_tau(3*M//2+1)-(WIDTH-1)
    # 2F/R+8F/R for F=D^(2/3), plus the 2^-192 integral tail.
    assert double_bits < -200 and M//12 > 200
    raw = 2 / (Y*(WIDTH-385)*LO) + Q(1, 2**191)
    charge = B / (Q(62, 1000)*(1-Q(1, 2**25)))
    risk = charge*raw
    assert risk < Q(1, 10**6) and charge < 2**28
    adjusted = local_model(B, 2)-risk-Q(1, 2**128)
    independent = binomial(B, 2, RATE)
    mixtures = [sum(binomial(B, 2, RATE*(1+s*w)) for s in (-1, 1))/2
                for w in (Q(1, 4), Q(1, 2), 1)]
    assert Q(55, 100) < adjusted < independent
    seconds = (YEAR-75-2*DAYS)*86400
    print("B, minimum bits, double-small log2 cap, risk",
          B, (B+comb(B, 2)).bit_length(), double_bits, float(risk))
    print("independent, adjusted, two-rate mixtures", independent, float(adjusted), mixtures)
    print("total selection seconds, per endpoint at parity", float(seconds), float(seconds/2))


def decode_circle(field, z, size, value):
    """Return a uniquely specified support of size <= 2, or None if absent."""
    q = 1 << (field.degree//2)
    assert (q+1) % size == 0 and size % 3
    if not value:
        return ()
    conjugate = field.power(value, q)
    if field.mul(value, conjugate) == 1:
        roots = [value]
    else:
        product = field.mul(value, field.inverse(conjugate))
        roots = split_roots(field, [product, value, 1])
    if roots is None or any(field.power(x, size) != 1 for x in roots):
        return None
    return logarithms(field, z, roots, size)


def checksum(field, z, indices):
    value = 0
    for i in indices:
        value ^= field.power(z, i)
    return value


def decoder_controls():
    for degree, size in ((4, 5), (8, 17), (12, 65), (50, B)):
        baby_steps.cache_clear()
        start = perf_counter()
        field = Field(degree)
        z = field.generator(size)
        assert field.power(z, size) == 1
        positions = (0, 1, B//2, B-2, B-1) if size == B else range(size)
        observed = {}
        for k in range(3):
            for subset in combinations(positions, k):
                value = checksum(field, z, subset)
                assert value not in observed
                observed[value] = subset
                assert decode_circle(field, z, size, value) == subset
        elapsed = perf_counter()-start
        if size == 5:
            for k in range(3, 6):
                for subset in combinations(positions, k):
                    value = checksum(field, z, subset)
                    assert decode_circle(field, z, size, value) == tuple(
                        i for i in positions if i not in subset)
        print("degree, order, generator, exact small supports, seconds",
              degree, size, z, len(observed), elapsed)


def raw_check():
    totals = Counter()
    for m in SMALL:
        d = 2**m
        strip = 2**(3*m//4)
        primes = primes_through(d)
        for r in range(1, strip, 2):
            n = d*d-d*r+1
            ds = divisors(n)
            small = [a for a in ds if a < d]
            pairs = [(a, n//a) for a in small if a < n//a < d]
            assert len(ds) % 2 == 0 and len(small) == len(ds)//2+len(pairs)
            assert len(small) % 2 == (support(n, primes)+len(pairs)) % 2
            for a, b in pairs:
                u, v = d-a, d-b
                h, rem = divmod(u*v, d)
                assert u < r and v < r and rem == 1 and 1 <= h < isqrt(d)+1
            totals["positions"] += 1
            totals["two-small pairs"] += len(pairs)
            totals["changed parity"] += len(pairs) % 2
            totals["primes"] += len(ds) == 2
            totals["composite passes"] += len(ds) > 2 and len(small) % 2
            if len(ds) == 2:
                assert small == [1]
    print("strip census", dict(totals))


def progression(m):
    d = 2**m
    raw = 2**(3*m//4-1)
    length = 15 << ((raw//75).bit_length()-1)
    step = 2*d*length
    starts = [d*d-d*(2*u+1)+1 for u in range(length)]
    return d, length, step, [c for c in starts if gcd(c, 15) == 1]


def locations(d, step):
    return [(a, pow(step, -1, a)) for a in range(3, d, 2) if gcd(a, 15) == 1]


def direct(start, data, size):
    mask = (1 << size)-1
    for a, inverse in data:
        j = start*inverse % a
        if j < size:
            mask ^= 1 << j
    return mask


def endpoint_table(field, z, size):
    """Only for size five. Index the tiny table by d and j modulo size."""
    tags = powers(field, z, size)
    return {i: [field.mul(tag, field.inverse(1 ^ tags[i])) for tag in tags]
            for i in range(1, size)}


def endpoints(start, data, table, size):
    first = second = 0
    for a, inverse in data:
        j = start*inverse % a
        weights = table[a % size]
        first ^= weights[j % size]
        second ^= weights[((j-size) % a) % size]
    return first, second


def compare():
    timings, totals, tested, hits, blocks = (Counter() for _ in range(5))
    size = 5
    with timed(timings, "setup"):
        field = Field(4)
        z = field.generator(size)
        table = endpoint_table(field, z, size)
    for m in BLOCKS:
        with timed(timings, "common"):
            d, length, step, starts = progression(m)
        with timed(timings, "residues"):
            data = locations(d, step)
        primes = primes_through(d)
        totals["raw"] += length*size
        totals["blocks"] += len(starts)
        for c in starts:
            with timed(timings, "common"):
                pool = [c-step*j for j in range(size)]
            assert all(gcd(n, 15) == 1 for n in pool)
            assert all(gcd(a, b) == 1 for a, b in combinations(pool, 2))
            with timed(timings, "locations"):
                mask = direct(c, data, size)
            with timed(timings, "sum"):
                left, right = endpoints(c, data, table, size)
                decoded = decode_circle(field, z, size, left ^ right)
            actual = tuple(i for i, n in enumerate(pool)
                           if sum(a < d for a in divisors(n)) % 2)
            assert mask == sum(1 << i for i in actual)
            assert left ^ right == checksum(field, z, actual)
            if len(actual) <= 2:
                assert decoded == actual
            else:
                totals["over capacity"] += 1
            for endpoint, value in ((c, left), (c-size*step, right)):
                reflected = endpoints(-endpoint, data, table, size)[0]
                zeros = sum(endpoint % a == 0 for a, _ in data)
                assert field.power(value, 4) == reflected ^ (zeros % 2)
                totals["conjugation"] += 1
            for name in ("uniform", "TF23", "direct", "decoded"):
                with timed(timings, name):
                    if name == "uniform":
                        selected = pool
                    elif name == "TF23":
                        selected = [n for n in pool if all(n % p for p in WITNESSES if p > 5)]
                    elif name == "direct":
                        selected = [n for j, n in enumerate(pool) if mask >> j & 1]
                    else:
                        selected = [pool[decoded[0]]] if decoded else []
                    proofs = label(selected, 1, m, Counter())
                positives = {n for n, w in zip(selected, proofs) if w < 0}
                if name == "uniform":
                    truth = positives
                    assert truth == {n for n in pool if factor(n, primes) == [(n, 1)]}
                if name != "decoded":
                    assert positives == truth
                assert positives <= truth
                tested[name] += len(selected)
                hits[name] += len(positives)
                blocks[name] += bool(positives)
    print("small blocks", dict(totals))
    for name in tested:
        seconds = timings["common"]+timings[name]
        if name == "direct":
            seconds += timings["residues"]+timings["locations"]
        elif name == "decoded":
            seconds += timings["residues"]+timings["setup"]+timings["sum"]
        lift = hits[name]*tested["uniform"]/(tested[name]*hits["uniform"])
        print(name, "tested, hits, blocks hit, misses, lift, seconds",
              tested[name], hits[name], blocks[name], hits["uniform"]-hits[name], lift, seconds)


if __name__ == "__main__":
    budget()
    decoder_controls()
    raw_check()
    compare()
