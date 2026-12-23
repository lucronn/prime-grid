"""Finite CRT, affine Walsh and polynomial phase controls for the one-layer family."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import ceil, cos, gcd, pi, prod
from cmath import exp

from cycle_bit import SQUARE_SECONDS
from probe import HI, LO
from quadratic_fiber import DIGITS
from quadratic_single_bounds import B, LIVE, M, N
from quadratic_support import exp_interval


def direct_crt():
    """Compare the centered expansion against the original divisor weights."""
    counts = Counter()
    for primes, roots in (((3, 5, 7), ((0,), (1, 4), (2, 5))),
                          ((5, 7, 11), ((0, 1), (2,), (3, 8)))):
        modulus = prod(primes)
        local = {p: Q(len(values), p-len(values)) for p, values in zip(primes, roots)}
        for cutoff in (7, 15, 35, 100, modulus):
            f, g, mu = {1: Q(1)}, {1: Q(1)}, {1: 1}
            for p, values in zip(primes, roots):
                for d in list(f):
                    if p*d <= cutoff:
                        f[p*d] = f[d]*Q(len(values), p)
                        g[p*d] = g[d]*local[p]
                        mu[p*d] = -mu[d]
            total = sum(g.values())
            weights = {d: mu[d]*sum(g[e] for e in g if e % d == 0)/(f[d]*total) for d in g}
            values = []
            for x in range(modulus):
                hit = prod(p for p, forbidden in zip(primes, roots) if x % p in forbidden)
                direct = sum(weight for d, weight in weights.items() if hit % d == 0)
                eta = {p: (-1 if hit % p == 0 else local[p]) for p in primes}
                centered = sum(prod(eta[p] for p in primes if j % p == 0) for j in g)/total
                assert direct == centered
                values.append(centered**2)
            assert sum(values) == modulus/total
            counts["CRT inputs"] += modulus
            phases = [exp(2j*pi*t/modulus) for t in range(modulus)]
            table = list(map(float, values))
            for a in range(1, modulus):
                d = modulus//gcd(a, modulus)
                bound = prod(3*local[p] for p in primes if d % p == 0)/total
                coefficient = sum(y*phases[a*x % modulus] for x, y in enumerate(table))/modulus
                assert abs(coefficient) <= float(bound)+1e-11
                counts["Fourier checks"] += 1
                if not any(u*v//gcd(u, v) % d == 0 for u in g for v in g):
                    assert abs(coefficient) < 1e-11
                    counts["absent support"] += 1
    print("Centered Selberg", dict(counts))


def pivots(rows):
    """Extract information positions by eliminating the lowest set bit."""
    basis = {}
    for word in rows:
        while word:
            bit = word & -word
            if bit not in basis:
                basis[bit] = word
                break
            word ^= basis[bit]
    return sum(basis)


def spaces(n):
    """All binary row spaces, by unique reduced row echelon form."""
    for rank in range(n+1):
        for leading in combinations(range(n), rank):
            cells = [(i, j) for i, pivot in enumerate(leading)
                     for j in range(pivot+1, n) if j not in leading]
            for bits in range(1 << len(cells)):
                rows = [1 << j for j in leading]
                for k, (i, j) in enumerate(cells):
                    rows[i] |= (bits >> k & 1) << j
                yield rows


def affine_checks():
    counts = Counter()
    for n in range(1, 6):
        phases = [(a, d) for d in (3, 5, 7, 9) for a in range(1, d) if gcd(a, d) == 1]
        roots = [[exp(2j*pi*(a*x % d)/d) for x in range(2**n)] for a, d in phases]
        for rows in spaces(n):
            first = pivots(rows)
            second = pivots([row & ~first for row in rows])
            deleted = first | second
            assert first.bit_count() == len(rows) and deleted.bit_count() <= 2*len(rows)
            cells = {}
            for x in range(2**n):
                key = tuple((row & x).bit_count() % 2 for row in rows)
                cells.setdefault(key, []).append(x)
            assert len(cells) == 2**len(rows)
            counts["spaces"] += 1
            counts["leaves"] += len(cells)
            for (a, d), powers in zip(phases, roots):
                factors = [abs(cos(pi*min(z, d-z)/(2*d)))
                           for z in (a*2**(i+1) % d for i in range(n))]
                cap = prod(y for i, y in enumerate(factors) if not (deleted >> i & 1))
                smaller = prod(y for i, y in enumerate(factors) if not (first >> i & 1))
                for values in cells.values():
                    value = abs(sum(powers[x] for x in values))/len(values)
                    assert value <= cap+1e-11
                    counts["leaf frequencies"] += 1
                    counts["one-set failures"] += value > smaller+1e-11
    assert counts["one-set failures"] > 0
    print("Affine deletion", dict(counts))


def cube_checks():
    """Literal binary differences, compared with the factored Gowers norm."""
    counts = Counter()
    for order in range(2, 8):
        n = 3 if order <= 4 else 2
        for a, d in ((1, 3), (2, 7)):
            phases = [exp(2j*pi*a*x/d) for x in range(1 << n)]
            means = [phases]
            for _ in range(order):
                means = [[row[x]*row[x ^ h].conjugate() for x in range(1 << n)]
                         for row in means for h in range(1 << n)]
            actual = sum(map(sum, means))/(len(means)*(1 << n))
            expected = prod(1-(1-cos(2*pi*a*2**(i+order-1)/d))/2**order for i in range(n))
            assert abs(actual-expected) < 1e-10
            counts["cube vertices averaged"] += len(means)*(1 << n)
    print("Polynomial phases", dict(counts))


def progression_cost():
    """Reuse the certified rational ceilings for the full progression."""
    path = (2*N-2)*SQUARE_SECONDS+Q(2*N-M-1, 1000)
    reserve = 75*86400+Q(LIVE, 1000)
    return path, reserve


SURVIVAL = Q(91378, 100000)
OVERHEAD = Q(10648, 1000)


def report(label, cap):
    path, reserve = progression_cost()
    attempts = ceil(Q(1, 2)/cap)
    years = ((attempts+1)*path+reserve)/(365*86400)
    print("Model, probability cap, 9/10 attempts, minimum tests, years",
          label, float(cap), float(9*cap), float(10*cap), attempts, float(years))


def linear_caps():
    # For j<=4096 use a geometric envelope q^j for 2^(-j+2r/L).
    for rank, bits, q_milli in ((100_000, 500_000, 502), (1_000_000, 500_000, 517),
                                (10_000_000, 500_000, 692), (13_000_000, 500_000, 763),
                                (15_000_000, 500_000, 814), (17_000_000, 360_000, 868)):
        q = Q(q_milli, 1000)
        assert 1 < q*exp_interval((1-Q(4*rank, DIGITS-8192))*LO)[0]
        assert 924**16 < 1000**16//3
        assert DIGITS//8192 >= 1600 and 8192*2**80 < 3**100
        # All bins beyond 4096 have at least 42 or 59 blocks.
        blocks = DIGITS//(4*bits)
        exponent = Q(4*rank, DIGITS-4*bits)+2*Q(924, 1000)**blocks/LO+Q(13, 125)
        assert exponent < Q(19, 20)
        # Common primes beyond the sieve use 4096-bit prefixes at every p.
        assert DIGITS//4096 > 1600 and 4096-2*rank//(DIGITS//4096) > 200
        v = 4*q**26/(1-q)
        h = 6*v*(1-q**25)/(1-6*q**25)
        inflation = exp_interval(Q(4*bits, 25*(B-2)))[1]
        tiny = Q(1, 2**70)
        gcd_loss = (1+tiny)*v+tiny
        relative = ((1+tiny)*h+tiny)*inflation
        mass = (Q(623, 2000)*bits*LO-1)/OVERHEAD
        cap = (1+relative)/(mass*(SURVIVAL-gcd_loss))
        assert 10*cap < Q(1, 2)
        report(("affine", rank, bits), cap)


def population_cap():
    rank, bits, start = 20_000_000, 100_000, 210
    q = Q(96, 100)
    assert 1 < q*exp_interval((1-Q(4*rank, DIGITS-4*bits))*LO)[0]
    blocks = DIGITS//(4*bits)
    assert 2*bits*Q(924, 1000)**blocks < Q(1, 100)
    v = 4*q**(start+1)/(1-q)
    h = 6*v*(1-q**start)/(1-6*q**start)
    assert Q(4*bits, start*(B-2)) < Q(1, 10000)
    relative = Q(102, 100)*h
    # Bound the omitted split Euler factors directly at s=1+t.
    length = start*HI+3
    t = 1/(2*length)
    odd_zeta = (1+t)**2/(2*t)
    wheel = Q(272, 100)*odd_zeta
    assert Q(1234, 1000)*Q(112, 100)*wheel < 580
    assert exp_interval(Q(8622, 100000)*Q(B, B-1)+Q(2*6_330_893, 25*(B-1)))[1] < Q(112, 100)
    mass = (Q(623, 2000)*bits*LO-1)/580
    cap = (1+relative)/(mass*SURVIVAL)
    assert 10*cap < Q(1, 2)
    report(("whole tree", rank, bits), cap)


def nonlinear_caps():
    bits = 1100
    assert 2*bits < 2**12 and Q(4*bits, 25*(B-2)) < Q(1, 10000)
    assert (1+Q(31, 100))**100 < 2**39
    assert (1+Q(14, 100))**100 < 2**19 and (1+Q(2, 100))**100 < 2**3
    for x, multiplier in ((Q(118, 100), 31), (Q(2), 14), (Q(4), 2)):
        # Lower exponential via a finite sum of positive terms.
        s = term = Q(1)
        for i in range(1, 13):
            term *= x/i
            s += term
        assert s*multiplier > 100
    assert exp_interval(Q(1))[0]**16 > 2**22
    mass = (Q(623, 2000)*bits*LO-1)/OVERHEAD
    for order in range(3, 8):
        worst = None
        for j in range(26, 2*bits+1):
            blocks = DIGITS//(2*j)
            x = Q(blocks, 4**order)
            if x >= 16:
                log_sum = 27-2*x/HI
            else:
                assert x >= Q(118, 100)
                slope = 3 if x >= 4 else 19 if x >= 2 else 39
                log_sum = 1+Q(2*j*slope, 100)
            exponent = 1-Q(112*j, 125)+log_sum
            if worst is None or exponent > worst[0]:
                worst = exponent, j
        rank = int(-worst[0])-28
        assert rank > 0
        cap = (1+Q(1, 2**15))/(mass*SURVIVAL)
        assert 10*cap < Q(1, 2)
        print("Degree, worst exponent and bin, decision depth", order-1, float(worst[0]), worst[1], rank)
    report("nonlinear trees", cap)


if __name__ == "__main__":
    direct_crt()
    affine_checks()
    cube_checks()
    linear_caps()
    population_cap()
    nonlinear_caps()
