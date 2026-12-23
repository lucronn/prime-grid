"""Cycle-bit estimates and a fully charged factor-assisted control census."""

from collections import Counter
from fractions import Fraction as Q
from math import factorial, gcd

from binary_rank import BASE, label, timed
from cf_sieve import PRIMORIAL
from character import jacobi
from overlap import RAW, SIEVE
from overlap_check import factor
from probe import DAYS, HI, LO, M, YEAR, check_constants
from structure import primes_through


SQUARE_SECONDS = Q(66_899_224, 10**10)
SMALL_EXPONENTS = (5, 6, 7, 9, 10, 11)
WITNESSES = [p for p in BASE if p <= 23]
DEEPER = [p for p in BASE if p > 23]


def prime_divisor_risk(s):
    """Union bound for any high-order prime divisor of a composite in the block."""
    r = M-s
    assert 1000 < r < 2**28
    # Each log of r or (r-2)/2 is bounded above by 28 log 2.
    small_prime = HI + 4*28*HI + 20/(r*LO)
    small_cofactor = 4*(1/((r-2)*LO) + 28*HI)
    large_cofactor = 5 + 4*HI
    total = small_prime + small_cofactor + large_cofactor
    assert total < 164
    return RAW*total/2**s


def search_budget():
    """Include discarded blocks, one proof, an independent replay and downtime."""
    check_constants()
    assert RAW < 2**27 and PRIMORIAL + 256 < M-2
    assert primes_through(1024)[128] < 2**SIEVE
    gap = 100_000
    low = RAW*62//1000-gap
    high = RAW//16+gap
    supply_risk = Q(RAW, 16*gap**2) + Q(1, 2**254)
    witness_risk = Q(RAW, 2**128) + Q(1, 2**254)
    rate = Q(178, 100)*SIEVE*low/(2*M)
    hit = 1 - 1/sum(rate**i/factorial(i) for i in range(14))
    available = (YEAR-75-2*DAYS)*86400/high
    print("supply range, total seconds per survivor", low, high, float(available))
    print("supply risk, witness risk", float(supply_risk), float(witness_risk))
    for s in (80, 64, 54, 38):
        simple = 5*RAW*(1+M*HI)/2**s
        refined = prime_divisor_risk(s)
        squares = (s-1)*SQUARE_SECONDS
        success = hit - supply_risk - witness_risk - refined
        assert refined < simple and success > Q(1, 2)
        if s >= 54:
            assert refined < Q(1, 10**6)
        if s == 80:
            assert simple < Q(48, 10**9)
        print("s, simple and refined risk, seconds for squares and remainder, success",
              s, float(simple), float(refined), float(squares),
              float(available-squares), float(success))


def first_witness(n, bases=WITNESSES):
    """Return a negative Jacobi witness, zero for a factor, or None if unresolved."""
    for g in bases:
        if 1 < gcd(g, n) < n:
            return 0
        if jacobi(g, n) == -1:
            return g
    return None


def order_twos(q, g):
    """Compute the two-adic valuation of the order at a known odd prime."""
    odd = (q-1) // ((q-1) & -(q-1))
    residue = pow(g, odd, q)
    bits = 0
    while residue != 1:
        residue = residue**2 % q
        bits += 1
    return bits


def select(n, s, primes, counts):
    g = first_witness(n)
    if g is None:
        counts["unresolved"] += 1
        return True
    if not g:
        counts["direct factors"] += 1
        return False
    factors = factor(n, primes)
    counts["factorizations"] += 1
    return any(order_twos(q, g) >= s for q, _ in factors)


def compare():
    methods = ("uniform", "TF97", "s=3", "s=4", "s=m")
    totals = Counter()
    counts = {name: Counter() for name in methods}
    costs = Counter()
    for m in SMALL_EXPONENTS:
        d = 2**m
        with timed(costs, "common"):
            raw = [1 + k*d for k in range(d//2+1, d, 2)]
            pool = [n for n in raw if all(n % p for p in WITNESSES)]
        totals["raw"] += len(raw)
        selections = {}
        for name in methods:
            with timed(costs, name):
                if name == "uniform":
                    selected = pool
                elif name == "TF97":
                    selected = [n for n in pool if all(n % p for p in DEEPER)]
                else:
                    s = {"s=3": 3, "s=4": 4, "s=m": m}[name]
                    primes = primes_through(d)
                    selected = [n for n in pool if select(n, s, primes, counts[name])]
                evidence = label(selected, 1, m, Counter())
            positive = {n for n, w in zip(selected, evidence) if w < 0}
            if name == "uniform":
                truth = positive
                totals["primes"] += len(truth)
            assert positive == truth
            if name == "s=m":
                assert all(n in truth or first_witness(n) is None for n in selected)
            selections[name] = len(selected)
        totals.update(selections)
        print("m, raw, proved, sent to full test", m, len(raw), len(truth), selections)
    print("census", dict(totals))
    for name in methods:
        print(name, dict(counts[name]), "precision, lift, seconds through replay",
              totals["primes"]/totals[name], totals["uniform"]/totals[name],
              costs["common"]+costs[name])


if __name__ == "__main__":
    search_budget()
    compare()
