"""Exact library bounds and interpolation controls for specialize.md."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import gcd, prod

from binary_rank import BASE
from overlap_check import factor
from probe import M
from splits import endpoints
from structure import primes_through


def library_estimates(bits, height_bits, degree, cutoff):
    # Log₂ of the product of one polynomial's resultants and the constants.
    height = 2**height_bits
    length = 2*degree
    res_bits = length*(height+length.bit_length())
    budget = bits+(height+res_bits).bit_length()
    # For small p use p^(3/cutoff) < 2 and p^alpha > 3/2.
    assert 7**3 < 2**cutoff and 2**9 > (Q(3, 2))**10
    assert 11**9 > 8**10 and 1-Q(2, cutoff) > Q(9, 10)
    assert (2*degree+2).bit_length() < cutoff
    radius = bits+(3*degree).bit_length()+2-cutoff
    large = bits+budget+(5*degree).bit_length()-cutoff
    smooth = bits+2+9*degree*(cutoff+1).bit_length()-Q(2*(M-2*cutoff), cutoff)
    net = max(large, radius, smooth)+2
    assert net < -1000
    print("degree, per-polynomial budget bits, root, bad prime, smooth, joint log2 bounds",
          degree, budget, radius, large, float(smooth), float(net))


def specialization_estimates():
    assert 32*M+6 < 2**34
    assert 2**1024+32*M+6 < 2**1025
    assert 2**1024 * 2**1025 + 2**1024 < 2**2050
    # Words of length ≤40000 on 2^4096 signed inputs and reciprocals.
    words = 4098*40_000 + 16
    height = 2050+16+1
    assert words+height+2-M < -2_000_000
    # Up to three outputs, at most g+3 distinct input leaves in the ancestor DAG.
    g = 39_000
    assert (2*g+3).bit_length() == 17
    circuits = 4100*(g+3)+40*g+100
    assert circuits+g+2060+2-M < -4_000_000
    # For all inputs, a single clean large prime divisor suffices for short words.
    assert 32*4098+6+2060 < 133_300
    b = 140_000
    assert 3**9 > Q(5, 2)**10 and 1-Q(1, b) > Q(9, 10)
    smooth = 3+6*(b+1).bit_length()-Q(M-b, b)
    assert smooth < -1073 and 133_300+3-b < -6600
    print("prime word, circuit and all-input smooth log2 bounds",
          words+height+2-M, circuits+g+2060+2-M, float(smooth))


def interpolation():
    totals = Counter()
    for p, degree in product((2, 3, 5), range(1, 5)):
        cutoffs = [p**(degree*j+1) for j in range(3)]
        for leading in (1, 2):
            for rest in product(range(-2, 3), repeat=degree):
                if gcd(p, leading, *rest) == p:
                    continue
                classes = [set(), set(), set()]
                for k in range(p**4):
                    value = leading
                    for coefficient in rest:
                        value = value*k+coefficient
                    if value % p == 0:
                        classes[0].add(k % p)
                        if value % cutoffs[1] == 0:
                            classes[1].add(k % (p*p))
                            if value % cutoffs[2] == 0:
                                classes[2].add(k % (p**3))
                for solutions in classes:
                    assert len(solutions) <= degree
                    totals["root bounds"] += 1
                    totals["sharp"] += len(solutions) == degree
        if 2 <= degree <= p:
            for j in (2, 3):
                roots = {i*p**(j-1) for i in range(degree)}
                found = {k for k in range(p**j)
                         if prod(k-x for x in roots) % cutoffs[j-1] == 0}
                assert found == roots
                totals["sharp singular"] += 1
    print("interpolation", dict(totals))


def private(values, constants, primes):
    """Compare literal prime supports to repeatedly stripping all shared divisors."""
    all_values = values + constants
    supports = Counter(p for v in all_values for p, _ in factor(v, primes))
    total = prod(all_values)
    result = []
    for value in values:
        rest = total//value
        residual = value
        while (common := gcd(residual, rest)) > 1:
            residual //= common
        assert (residual > 1) == any(supports[p] == 1 for p, _ in factor(value, primes))
        result.append(residual > 1)
    return result


def split_privacy(s, n, pairs, primes):
    d = 2**s
    # Normalize each second endpoint wN-A to the primitive polynomial in k.
    values = {}
    constants = []
    for a, b in pairs:
        w = (a+b)//n
        content = gcd(w*d, w-a)
        key = (w*d//content, (w-a)//content)
        assert b % content == 0 and key[1]*d < key[0]
        values[key] = b//content
        constants.extend((a, content))
    return private(list(values.values()), constants, primes)


def support_checks():
    primes = primes_through(2048)
    totals = Counter()
    for s in (5, 6, 7, 9, 10):
        d = 2**s
        for k in range(d//2+1, d, 2):
            values = [k, k+1, k-1, k*k+1, k*k+k+1]
            result = private(values, [2, 3], primes)
            totals.update(values=len(values), private=sum(result), full=all(result))
            n = k*d+1
            if all(n % p for p in BASE if p <= 23):
                pairs = [(a, n-a) for a in endpoints(s)]
                flags = split_privacy(s, n, pairs, primes)
                totals["split factors"] += len(flags)
                totals["split private"] += sum(flags)
    print("direct and gcd supports", dict(totals))


if __name__ == "__main__":
    library_estimates(4096, 1024, 32, 16_384)
    library_estimates(256, 256, 1024, 2048)
    specialization_estimates()
    interpolation()
    support_checks()
