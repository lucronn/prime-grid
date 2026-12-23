"""Cyclotomic norm bounds and exact small real-norm candidates."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import ceil, isqrt

from binary_rank import BASE, label, timed
from overlap_check import factor
from probe import HI, LO, M, check_constants
from structure import primes_through


def norm(coefficients):
    """Absolute norm at a primitive root, reducing X^d = -1 at each step."""
    while len(coefficients) > 1:
        half = len(coefficients)//2
        result = [0]*half
        # F(X) = A(X²) + X B(X²). Its relative norm is A(Y)² - Y B(Y)².
        for parity, sign in ((0, 1), (1, -1)):
            terms = [(i, c) for i, c in enumerate(coefficients[parity::2]) if c]
            for i, a in terms:
                for j, b in terms:
                    k = i+j+parity
                    if k >= half:
                        result[k-half] -= sign*a*b
                    else:
                        result[k] += sign*a*b
        coefficients = result
    return abs(coefficients[0])


def real_norms(m):
    d = 2**(m-1)
    records = {}
    for a, b, j in product((-3, -1, 1, 3), (-2, -1, 1, 2), range(2, d//2)):
        polynomial = [0]*d
        polynomial[0] = a
        polynomial[1], polynomial[-1] = 1, -1
        polynomial[j], polynomial[-j] = b, -b
        square = norm(polynomial)
        value = isqrt(square)
        assert value*value == square and value % 2 == 1
        records[a, b, j] = value
    return records


def test_supply():
    cost = Counter()
    totals = Counter()
    for m in (6, 7, 8):
        d = 2**m
        with timed(cost, "generation"):
            raw = [(k << m)+1 for k in range(d//2+1, d, 2)]
            pool = [n for n in raw if all(n % p for p in BASE if p <= 17)]
        with timed(cost, "extension"):
            deep = [n for n in pool if all(n % p for p in BASE if p > 17)]
        with timed(cost, "norm generation"):
            records = real_norms(m)
            unique = set(records.values())
            targets = sorted(n for n in unique if d*d//2 < n < d*d and n % (2*d) == d+1)
            selected = [n for n in targets if all(n % p for p in BASE if p <= 17)]
        with timed(cost, "trial labels"):
            divisors = primes_through(d)
            factors = {n: factor(n, divisors) for n in raw}
            primes = {n for n in raw if factors[n] == [(n, 1)]}
            allowed = {n for n in raw if all(pow(q, e, d) in (1, d-1) for q, e in factors[n])}
            assert allowed == primes and set(targets) <= primes and selected == targets
        for name, inputs in (("uniform", pool), ("deep", deep), ("norm", selected)):
            with timed(cost, name + " tests"):
                proofs = label(inputs, 1, m, Counter())
            hits = {n for n, evidence in zip(inputs, proofs) if evidence < 0}
            assert hits == primes.intersection(inputs)
            totals[name] += len(inputs)
            totals[name + " primes"] += len(hits)
        totals.update(raw=len(raw), norms=len(records), distinct=len(unique),
                      hits=sum(n in primes for n in records.values()))
        print("m, attempts, distinct, in range, primes", m, len(records), len(unique),
              targets, len(primes))
    print("totals", dict(totals))
    print("seconds through testing and replay", {
        "uniform": cost["generation"] + cost["uniform tests"],
        "deep": cost["generation"] + cost["extension"] + cost["deep tests"],
        "norm": cost["norm generation"] + cost["norm tests"],
    })


def cluster_bound(s, b, degree_bits):
    # n = 2^(s-b), e = 2^(b-1), t <= 2^degree_bits, T=e*t, w=1+ln T.
    total_bits = b-1+degree_bits
    w = 1 + HI*total_bits
    w_bits = (ceil(w)-1).bit_length()
    assert 54 + 3*total_bits + 5*w_bits <= s-b
    # A denominator prime q with ord_{2^s}(q) <= T must have
    # q >= 2^(s-1-log2 T) - 1 by the odd square valuation.
    print("s, b, degree bits, denominator lower exponent", s, b, degree_bits,
          s-1-total_bits)


def bounds():
    check_constants()
    # Frobenius at seven, expressed in binary logarithms.
    assert 7**1000 > 2**2807
    lower = 2**31 * Q(1807, 16000) - M
    assert lower > 76_000_000
    assert (M-1) % 11 == 0 and M % 3 == 0
    # Complex-field Matveev constant including the height of the root of unity.
    assert (12*30**6)**2 * 3**11 < 2**84
    assert 1 + 55*HI < 40 and Q(360, 2**12) < Q(1, 8)
    # For w>=1, 2/log(3T)^3 > 1/(2w^3) using log(3)<3/2.
    assert Q(3, 2)**3 < 4 and LO > Q(1, 2)
    # n >= 2^54 T^3 w^5, so n/(16 w^3) dominates both costs.
    assert 2**50 - 2 > 4*M and Q(1, 32) + Q(4*M, 2**54) < LO/2
    cluster_bound(200, 1, 40)
    cluster_bound(M, 1, 55_365_406)
    cluster_bound(M, 23_000_000, 23_000_000)


if __name__ == "__main__":
    bounds()
    test_supply()
