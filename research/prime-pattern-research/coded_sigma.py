"""A single ordinary divisor sum with prime-position bits in CRT valuations."""

from collections import Counter
from fractions import Fraction as F
from functools import reduce
from itertools import combinations
from math import comb, gcd, isqrt, prod
from operator import xor
from time import perf_counter

from binary_rank import timed
from divisor_tags import one_or_two
from inverse_block import certify, fibonacci_replay
from overlap_check import factor
from primitive import divisors
from probe import HI, YEAR
from structure import primes_through
from summatory_price import DRAW, HALF, OPTIMUM, PRIMORIAL_BITS
from theta_block import binomial
from theta_decode import Field, split_roots
from word_sigma import BLOCK, HIGH_BITS, LOW_BITS, PROOF, RATE, S, local_sigma


def safe_primes(count=48):
    small = primes_through(97)[1:]
    result = []
    for t in range(2**35-1, 2**34, -2):
        r = (t << 35)+1
        q = 2*r+1
        if any(r % p == 0 or q % p == 0 for p in small):
            continue
        if pow(3, (r-1)//2, r) == r-1 and pow(2, r, q) == q-1:
            assert gcd(q, 3) == 1 and 2**70 < q < 2**71
            result.append(q)
        if len(result) == count:
            return result
    raise ArithmeticError("Insufficient certified primes")


def tag(field, x):
    return x | (field.power(x, 3) << field.degree)


def independent_mul(field, a, b):
    result = 0
    while b:
        if b & 1:
            result ^= a
        b >>= 1
        a <<= 1
        if a > field.order:
            a ^= field.modulus
    return result


def decode(field, bits, size):
    a = bits & field.order
    if not a:
        return ()
    b = bits >> field.degree
    xy = field.mul(field.power(a, 3) ^ b, field.inverse(a))
    if not xy:
        return (a,) if a <= size else ()
    roots = split_roots(field, [xy, a, 1])
    if not roots or len(roots) != 2 or not all(1 <= x <= size for x in roots):
        return ()
    assert reduce(xor, (tag(field, x) for x in roots)) == bits
    return tuple(sorted(roots))


def valuation_bits(residue, primes):
    return sum((residue % q == 0 and residue % (q*q) != 0) << i
               for i, q in enumerate(primes))


def offset_weights(primes, slope):
    modulus = prod(primes)**2
    base = 2*pow(slope, -1, modulus) % modulus
    weights = []
    for q in primes:
        part = modulus//(q*q)
        weights.append(part*((q-2)*pow(part*slope, -1, q*q) % (q*q)))
    return base, weights, modulus


def offset(bits, params):
    base, weights, modulus = params
    return (base+sum(v for i, v in enumerate(weights) if bits >> i & 1)) % modulus


def code_checks(primes):
    for degree in (4, 24):
        field = Field(degree)
        size = field.order if degree == 4 else OPTIMUM
        labels = list(range(1, 16)) if degree == 4 else [1, 2, 3, 4, size//2, size-1, size]
        used = primes[:2*degree]
        modulus = prod(used)**2
        # Check a symbolic unit in place of P. Only its invertibility is used.
        slope = 105*pow(2, S, modulus) % modulus
        params = offset_weights(used, slope)
        rows = {}
        for x in labels:
            cube = independent_mul(field, x, independent_mul(field, x, x))
            bits = tag(field, x)
            assert bits == x+(cube << degree)
            value = slope*offset(bits, params) % modulus
            for i, q in enumerate(used):
                assert value % (q*q) == (q if bits >> i & 1 else 2)
            rows[x] = value
        stats = Counter()
        for count in range(4 if degree == 4 else 3):
            for support in combinations(labels, count):
                # Multiplication by a unit models a nonsingular composite background.
                residue = 31*prod(rows[x] for x in support) % modulus
                observed = valuation_bits(residue, used)
                proposal = decode(field, observed, size)
                if count <= 2:
                    assert observed == reduce(xor, (tag(field, x) for x in support), 0)
                    assert proposal == support
                    stats["decoded"] += 1
                else:
                    stats["triples"] += 1
                    stats["triple proposals"] += bool(proposal)
                    stats["triple wrong first"] += bool(proposal) and proposal[0] not in support
        print("degree, code controls", degree, dict(stats))


def triangular(n):
    return n*(n+1)//2


def cumulative(n):
    limit = isqrt(n)
    return (sum(d*(n//d) for d in range(1, limit+1))
            +sum(triangular(n//k)-triangular(limit) for k in range(1, n//(limit+1)+1)))


def local_checks():
    stats = Counter()
    primes = primes_through(64)
    for n in range(1, 4096, 2):
        total = sum(divisors(n))
        assert total == cumulative(n)-cumulative(n-1)
        parts = factor(n, primes)
        for q in (11, 23, 47):
            assert total % (q*q) == local_sigma(parts, q*q)
            guarded = all(e+1 < (q-1)//2 for p, e in parts)
            forced = any(p % q == q-1 and e % 2 for p, e in parts)
            if guarded:
                assert forced == (total % q == 0)
            stats["pairs"] += 1
            stats["unguarded errors"] += forced != (total % q == 0)
            stats["composite singular"] += forced and parts != [(n, 1)]
    assert valuation_bits(sum(divisors(43*23)), [11]) == 1
    assert sum(divisors(3**4)) % 11 == 0
    print("divisor sums", dict(stats))


def tiny_blocks():
    primes = (11, 23)
    rows = []
    for s in (12, 13):
        d = prod(primes)**2
        first = d*(3*pow((1 << s)*d, -1, 5) % 5)
        params = offset_weights(primes, 5 << s)
        offsets = [offset(bit, params) for bit in (1, 2)]
        b = 0
        while 4*(first+5*(d*b+d-1)) < 1 << (2*s):
            row = [((first+5*(d*b+r)) << s)-1 for r in offsets]
            assert all(n % 5 == 2 and 4*(n+1) < 1 << (3*s) for n in row)
            rows.append(row)
            b += 1
    return primes, rows


def compare():
    times = Counter()
    with timed(times, "setup"):
        primes, rows = tiny_blocks()
    with timed(times, "factor setup"):
        trial = primes_through(isqrt(max(map(max, rows))))
    with timed(times, "extra"):
        extra = primes_through(97)
    stats = Counter()
    for row in rows:
        with timed(times, "selector"):
            parts = [Counter(dict(factor(n, trial))) for n in row]
            full = parts[0]+parts[1]
            sigma = local_sigma(full.items(), prod(primes)**2)
            bits = valuation_bits(sigma, primes)
            selected = [n for i, n in enumerate(row) if bits >> i & 1]
        labels = [part == Counter({n: 1}) for part, n in zip(parts, row)]
        actual = sum(v << i for i, v in enumerate(labels))
        stats["positive"] += bool(actual)
        stats["overlap"] += gcd(*row) != 1
        stats["prime positions"] += sum(labels)
        stats["decoding errors"] += actual != bits
        guarded = all(e+1 < 5 for e in full.values())
        clean = not any(p % q == q-1 for part, prime in zip(parts, labels)
                        if not prime for p in part for q in primes)
        if guarded and clean:
            assert actual == bits
            stats["clean"] += 1
        for name in ("uniform", "TF97", "selector"):
            with timed(times, name):
                choices = selected[:1] if name == "selector" else row
                for n in choices:
                    if name == "TF97" and any(n % p == 0 for p in extra):
                        continue
                    stats[name+" tests"] += 1
                    result = certify(n)
                    assert result == labels[row.index(n)]
                    if result:
                        assert fibonacci_replay(n)
                        stats[name+" hits"] += 1
                        break
    print("toy blocks, counts", len(rows), dict(stats))
    for name, extra in (("uniform", 0), ("TF97", times["extra"]),
                        ("selector", times["factor setup"])):
        print(name, "ms", (times["setup"]+times[name]+extra)*1000)


def price(primes):
    size = OPTIMUM
    modulus = prod(primes)**2
    assert size < 2**24 and size*HIGH_BITS+1 < (min(primes)-1)//2
    free = LOW_BITS-S-PRIMORIAL_BITS-modulus.bit_length()-1
    assert free > HALF+128
    # q/(q-1) factors for all forced unit coordinates.
    inflation = F(1, 1-F(len(primes), min(primes)))
    upper = RATE*HIGH_BITS/LOW_BITS*inflation
    conditional = one_or_two(size, upper=upper, offset_bits=modulus.bit_length())
    risk = 2*size*len(primes)*((1+HALF*HI)/(min(primes)-1)+DRAW)
    success = conditional-risk-DRAW
    assert success > F(1, 2)
    print("q first/24th/last, bits, free", primes[0], primes[23], primes[-1],
          modulus.bit_length(), free)
    print("h, conditional, contamination, adjusted", size, *map(float, (conditional, risk, success)))
    for width in (0, .25, .5, 1):
        mixture = sum(binomial(size, 2, RATE*(1+sign*width)) for sign in (-1, 1))/2
        print("mixture half width, adjusted", width, mixture-float(risk+DRAW))
    room = (YEAR-76)*86400-F(BLOCK, 1000)-2*PROOF
    print("index bytes, streamed weights, total days, seconds/position",
          (HIGH_BITS*size+7)//8, 49*((modulus.bit_length()+7)//8),
          float(room/86400), float(room/size))


if __name__ == "__main__":
    start = perf_counter()
    primes = safe_primes()
    print("safe primes seconds", perf_counter()-start)
    price(primes)
    code_checks(primes)
    local_checks()
    compare()
