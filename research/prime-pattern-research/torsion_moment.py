"""Power sums, short probes and full-block index costs for torsion_image.md."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import comb, factorial, gcd, lcm, prod

from binary_rank import lucas_trace
from overlap_check import factor
from probe import LO
from structure import primes_through
from summatory_price import OPTIMUM, PRIMORIAL_BITS
from word_sigma import BLOCK, C, HIGH_BITS, LOW_BITS, PROOF, S


def dickson_polynomial(q):
    prev, poly = [2], [0, 1]
    for _ in range(1, q):
        result = [0]+poly
        for i, c in enumerate(prev):
            result[i] -= c
        prev, poly = poly, result
    return poly


def evaluate(poly, x, n):
    value = 0
    for c in reversed(poly):
        value = (value*x+c) % n
    return value


def moment(n, parts, q, k):
    """Sum difference via the two tori of orders p-1 and p+1."""
    total = 0
    for p, _ in parts:
        for sign in (-1, 1):
            if (q*k) % (p+sign) == 0 and k % (p+sign):
                total += sign*(n//p)
    return total % n


def direct(n, q, k):
    return sum(lucas_trace(x, q*k, n)-lucas_trace(x, k, n)
               for x in range(n)) % n


def power_checks():
    stats = Counter()
    primes = primes_through(32)
    for q in (3, 5, 7, 11):
        poly = dickson_polynomial(q)
        for n in range(3, 512, 2):
            parts = factor(n, primes)
            if n % q == 1:
                k = (n-1)//q
                result = direct(n, q, k)
                assert result == moment(n, parts, q, k)
                if parts == [(n, 1)]:
                    assert result == n-1
                elif result:
                    stats["nonzero composites"] += 1
                stats["candidate degrees"] += 1
            if n > 127:
                continue
            xs = range(n)
            values = [evaluate(poly, x, n) for x in xs]
            traces = []
            for k in range(37):
                trace = moment(n, parts, q, k)
                assert direct(n, q, k) == trace
                traces.append(trace)
                # Expand X^k in the monic Dickson basis. The constant cancels.
                expanded = sum(comb(k, j)*traces[k-2*j] for j in range((k+1)//2))
                actual = sum(pow(y, k, n)-pow(x, k, n) for x, y in enumerate(values))
                assert actual % n == expanded % n
                if parts == [(n, 1)] and n % q == 1:
                    if k < (n-1)//q:
                        assert actual % n == 0
                    if k == (n-1)//q:
                        assert actual % n == n-1
                        stats["first degree"] += 1
                stats["degree pairs"] += 1
    print("power controls", dict(stats))


def block_checks():
    stats = Counter()
    primes = primes_through(250)
    for q in (3, 5, 7):
        values = [n for n in range(3, 121, 2) if n % q == 1 and n % (q*q) != 1]
        for a, b in combinations(values, 2):
            if gcd(a, b) > 1:
                continue
            parts = factor(a*b, primes)
            if any(p % q in (1, q-1) and p not in (a, b) for p, _ in parts):
                continue
            index = (a-1)*(b-1)//(q*q)
            total = direct(a*b, q, index)
            assert total == moment(a*b, parts, q, index)
            hits = [n for n in (a, b) if n in primes]
            assert a*b//gcd(total, a*b) == prod(hits)
            stats[len(hits)] += 1
    # A q-divisible index masks an otherwise visible hit at 7.
    assert direct(7, 3, 2) == 6 and direct(7, 3, 6) == 0
    for start in range(1, 17):
        for step in range(1, 17):
            for size in (2, 3, 4, 7, 11):
                common = gcd(start, step)
                row = [start+i*step for i in range(size)]
                assert lcm(*row)*factorial(size-1)*common**(size-1) % prod(row) == 0
                stats["lcm checks"] += 1
    print("small block hit counts", dict(stats))


def probe_checks():
    stats = Counter()
    for q in (7, 11):
        poly = dickson_polynomial(q)
        derivative = [j*c for j, c in enumerate(poly) if j]
        for p in primes_through(61)[1:]:
            values = [evaluate(poly, x, p) for x in range(p)]
            for x in range(p):
                for y in range(p):
                    # Recurrence for the two-variable divided difference, including x=y.
                    prev, current = 0, 1
                    last, value = 2, y
                    for _ in range(1, q):
                        prev, current = current, (x*current+value-prev) % p
                        last, value = value, (y*value-last) % p
                    check = (evaluate(derivative, x, p) if x == y else
                             (values[x]-values[y])*pow(x-y, -1, p) % p)
                    assert check == current
                    if not current:
                        assert p % q in (0, 1, q-1)
                        stats["critical" if x == y else "collisions"] += 1
                    stats["pairs"] += 1
    print("divided differences", dict(stats))


def bounds():
    for bits, h in ((107, OPTIMUM), (521, BLOCK)):
        extra_bits = bits if bits == 107 else 0
        common_bits = (2*(C-1)).bit_length()+extra_bits
        # a_i > 2^(LOW_BITS-bits-1), gcd(a_1,step) <= 2(C-1)t.
        lower_bits = h*(LOW_BITS-bits-1-common_bits-25)
        assert lower_bits > h*332_192_000
        ladder = F((bits-1)*h)*PROOF/(2*HIGH_BITS-S+4)
        free = LOW_BITS-S-PRIMORIAL_BITS-(214 if bits == 107 else 546)-1
        assert free-150_000_000-1 >= 20_000_000
        # Stop before enumerating any target-size integer.
        bad_factors = 150_000_000//25
        ratio = 1/(F(31, 1000)*(1-F(bad_factors, BLOCK))*(1-F(1, 2**bits-1)))
        per_slot = 2*ratio/(20_000_000*LO)
        assert 5*per_slot < F(29, 10**6)
        # Each of 2^128 probes at every position has a small specialized numerator.
        exponent = 25+128+bits+10_000_000+35-20_000_000
        assert exponent < -9_999_000
        probes = (LOW_BITS-bits-2)//2
        print("bits, literal index bit floor, bytes, (bits-1) products days",
              bits, lower_bits, lower_bits//8, float(ladder/86400))
        print("slope inflation, one, five, log2 hit-menu cap, random-pair log2 scale",
              float(ratio), float(per_slot), float(5*per_slot), exponent, probes)


if __name__ == "__main__":
    power_checks()
    block_checks()
    probe_checks()
    bounds()
