"""Finite certificates for the memory and recurrence tests in quadratic_prefix.md."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import factorial, gcd, isqrt, prod

from flint import ctx

from quadratic_band import N as LIVE
from quadratic_log import FIRST, LAST, M, P, SIZE, is_prime, scalar_log
from quadratic_prefix import MOD


def quotient_ranges():
    active = LIVE - (LIVE+13)//14
    large = active - ((LAST//7-FIRST)//6+1)
    half = (M-1)//2
    primes = [5, 7, 11, 13, 17, 19, 23]
    assert prod(primes)*29 > LAST
    density = prod(F(r-1, r) for r in primes+[P])
    assert density > F(49, 100)
    squarefree = 1-F(1, 4)-F(1, 9)-F(1, 6)-F(1, P)
    assert min(squarefree, F(49, 100))*large > 2**20
    assert LAST < 2**29 and 2*LAST < 2**30
    assert (LAST**2-FIRST**2)//6 < 2**55
    print("Active, high slopes, one-sided exponent", active, large, half+20)
    print("Unrestricted and squarefree proportion bounds", float(density), float(squarefree))

    # Verify the separation proof including label-to-label and cross-endpoint collisions.
    slopes = [1+6*j for j in range(30)]
    checked = 0
    for k_bits in (5, 7, 9):
        cap = 2**k_bits
        scale = 58*cap**2
        for s in slopes:
            if 7*s <= slopes[-1]:
                continue
            for d in range(2, cap+1):
                if gcd(s, d) != 1 and any(d % (r*r) == 0 for r in range(2, isqrt(d)+1)):
                    continue
                for offset in (0, 1):
                    y = (scale*s*s+offset)//d
                    for other in slopes:
                        # All e producing y fall in this closed interval even if
                        # the second endpoint is chosen independently.
                        lo = scale*other**2//(y+1)+1
                        hi = (scale*other**2+1)//y
                        if lo <= hi:
                            assert s == other and lo == d == hi
                    checked += 1
    print("One-sided reduced rows checked", checked)


def high_grid():
    # Spiked differences at two arguments of the actual p-only recursion.
    x = isqrt(2**61//(15*29))
    at_most = (x-FIRST)//6+1
    active = LIVE - (LIVE+13)//14
    guaranteed = active-at_most-6*((SIZE+P-1)//P)
    assert guaranteed == 202_476
    assert scalar_log(2) % P == 913
    assert 29*LAST**2 < 2**63
    exponent = 83_048_068
    for shift, step, odd_factors in (
            (61, P*9*3923*11**2*5*19**2, [3, 3923, 11, 3, 5, 19, 3]),
            (63, P*31**2*25, [31, 5])):
        m = (M+shift)//2
        assert m*2-M == shift and step < 2**47
        # |t| < 2^(exponent+47). The quotient remainder is below 2^-70.
        assert shift + 2*(exponent+48)+1 - (M-m-1) < -70
        assert exponent+47+shift < m-66
        for j, r in enumerate(odd_factors):
            offset = 2*j+1
            assert is_prime(r) and step % r == 0
            assert (pow(2, m, r)-offset) % r == 0
            possible_power = -offset % 8 in (1, r % 8)
            if possible_power:
                assert step % r**2 == 0 and (pow(2, m, r*r)-offset) % (r*r)
    print("Guaranteed active labels, rank exponent of two-state difference",
          guaranteed, exponent)

    # Check the floor identities on smaller analogues with direct integer division.
    count = 0
    for m in (223, 224):
        H = 1 << (2*m-385)
        for divisor in range(2, 16):
            C = H//divisor + 1
            h = (H+C-1)//C
            b = 1 << (385-m)
            for t in range(-16, 17):
                for offset in (0, 1):
                    n = (C << 385)+offset
                    q = (1 << m)-H*t
                    error = F(H*(abs(t)+1)**2+1, b-abs(t))
                    if error < F(1, C):
                        assert n//(C*(b+t)) == q
                        assert n//(C*(b+t)+1) == q-h
                        count += 1
    assert count
    print("Reduced high quotient checks", count)


def sieve_bound():
    # Bounds are relative to R for a single fiber and X for the whole square.
    bits = 83_000_000
    z_bits = 5_000_000
    log_two_lower = F(69, 100)
    log_two_upper = F(7, 10)
    lower = sum(F(2, (2*j+1)*3**(2*j+1)) for j in range(3))
    assert log_two_lower < lower and lower + F(2, 7*3**7)*F(9, 8) < log_two_upper
    # Central binomial lower bound minus small prime powers and primes <= X/3.
    assert (2*bits+1)**2 < 2**60 and bits > 200
    prime_density = (F(1, 3)-F(1, 2**80))/(2*bits)-F(1, P**3)-F(1, 2**80)
    assert prime_density > F(2, 10**9)
    # The totient ratio for |Delta|<X, by a zeta comparison up to 2^30.
    exponent = 1+(2*log_two_upper+3)/(30*log_two_lower) + F(2*bits, 30*(2**30-1))
    bound = sum(exponent**j/factorial(j) for j in range(12))
    bound += exponent**12/factorial(12)/(1-exponent/13)
    assert (1+30*log_two_upper)*bound < 80
    retain = 1-F(2*(z_bits+2), 4*z_bits)
    assert retain > F(49, 100)
    assert 16*z_bits < bits-100
    log_z = z_bits*log_two_lower
    single = 1/(retain*log_z)+F(1, 2**100)
    pair = 80/(retain*log_z**2)+F(1, 2**100)
    assert single < F(6, 10**7) and pair < F(16, 10**12)
    powers = F(1, 2**80)
    singleton = (prime_density-pair/2-powers)/single
    assert singleton > F(1, 512)
    heavy = F(36, 10**10)
    margin = F(1, 10**13)
    edges = (prime_density-heavy/2-powers/margin)/single
    assert edges > F(1, 2**13)
    assert 199*(pair+margin) < heavy
    graph_bits = (bits-14)*99//100
    assert graph_bits > 82_000_000
    assert 2*bits < (M-1)//2-2
    print("Finite prime density, one fiber, two fibers", float(prime_density),
          float(single), float(pair))
    print("High singleton fraction, low graph fraction, width exponents",
          float(singleton), float(edges), bits-9, graph_bits)


def selberg_control():
    checks = 0
    for difference in (2, 6, 30, 70):
        for limit in (4, 8, 16, 64):
            primes = [2, 3, 5, 7, 11, 13]
            data = {}
            for k in range(len(primes)+1):
                for subset in combinations(primes, k):
                    q = prod(subset)
                    if q > limit:
                        continue
                    rho = prod(1 if difference % r == 0 else 2 for r in subset)
                    density = F(rho, q)
                    g = prod(F(1, r-1) if difference % r == 0 else F(2, r-2) for r in subset)
                    data[q] = (density, g, (-1)**k)
            G = sum(g for _, g, _ in data.values())
            weights = {}
            for d, (density, _, sign) in data.items():
                weights[d] = sign*sum(g for q, (_, g, _) in data.items() if q % d == 0)/(density*G)
                assert abs(weights[d]) <= 1
            exact = sum(weights[d]*weights[e]*data[d][0]*data[e][0]/data[gcd(d, e)][0]
                        for d in weights for e in weights)
            assert weights[1] == 1 and exact == 1/G
            checks += 1
    print("Exact Selberg minima checked", checks)


def digit_controls():
    top = 1 << 16
    jumps = [0]*top
    primes = bytearray([1])*top
    for r in range(2, top):
        if not primes[r]:
            continue
        primes[r*r::r] = bytes(len(range(r*r, top, r)))
        if r != P:
            n = r
            while n < top:
                jumps[n] = scalar_log(r)
                n *= r
    values = [0]*top
    for n in range(1, top):
        values[n] = (values[n-1]+jumps[n]) % MOD
    for m in range(4, 9):
        r = 1 << m
        high = {tuple(values[h*r:(h+1)*r]) for h in range(r//2, r)}
        low = [tuple(values[r*r//2+s:r*r:r]) for s in range(r)]
        pairs = {(low[s-1], low[s]) for s in range(1, r, 2)}
        for h in range(r//2, r):
            for s in range(1, r, 2):
                assert (low[s][h-r//2] - low[s-1][h-r//2]) % MOD == jumps[h*r+s]
        print("Half bits, high states, low states, ordered low pairs",
              m, len(high), len(set(low)), len(pairs))
    for m in range(4, 16):
        for delta in range(1-2**(m-2), 2**(m-2)):
            assert jumps[2**m+2*delta] % P == 913*(delta == 0)


if __name__ == "__main__":
    ctx.threads = 1
    quotient_ranges()
    high_grid()
    sieve_bound()
    selberg_control()
    digit_controls()
