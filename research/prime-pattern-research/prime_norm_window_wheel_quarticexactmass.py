"""Outward arithmetic for the exact-gcd large sieve and a deterministic TF22 history."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import exp, factorial, fsum, gcd, isqrt, log, prod, sqrt

from prime_norm_window_wheel_quarticcondition import NOMINAL, TOP, cap


LOW = 15000
HIGH = cap.HIGH
K = 2150
C = 115
Q = 1 << 21
BOUND = HIGH//K
SCALE = cap.SCALE


def odd_primes(bound):
    flags = bytearray([1])*((bound+1)//2)
    for p in range(3, isqrt(bound)+1, 2):
        if flags[p//2]:
            start = p*p//2
            flags[start::p] = bytes(len(range(start, len(flags), p)))
    return (2*i+1 for i in range(1, len(flags)) if flags[i])


def constants(base):
    # Each bound below is rounded against the desired inequality.
    assert cap.exp_lower(F(1857, 100)) > HIGH
    assert cap.exp_lower(F(895, 100)) > F(HIGH, LOW)
    assert cap.exp_lower(F(11)) > BOUND and cap.exp_lower(F(45)) > 2**64+1
    assert BOUND == 53488 and 115*1857 < 100*K and Q**4 > 2**64
    assert 10+11+2*(11+45+4556) < 9400 < LOW
    assert 11+4500+45+13+19+22-LOW//2 < -2800
    assert (1+2**64)*3**8*4**100*10**70 < factorial(100)
    assert 10*(HIGH-LOW) == 1149850000
    pi_lower = 3.14159
    relative = 1.00001
    assert (1+.1/LOW < relative and
            relative/(2*pi_lower)+2/LOW+relative**2/(8*pi_lower)
            +2/LOW**2+relative/LOW < .20)
    assert .20*sqrt(1.106) < .22 and .22*2.1 < .47 and log(2)*1.106**2/2 < .43
    assert .5-2.25*log(LOW)/LOW > .498 and .498*LOW > 7400
    assert 1e-6+1.00001*(1+4/7400) < 1.001 and 1.001/.498 < 2.1
    assert 1.01/.498*(3+1/log(LOW)) < 6.31
    assert .105 < exp(.1)-1 < .105171
    assert .105171*(1+1/LOW**2)+1e-7 < .10518
    assert .25-(.5*(11-log(.105))+1.375*log(LOW)+181)/LOW > .2366
    assert .10518/.236 < .447 and 4*.447*6.31*10*(1+.1/LOW)**2 < C

    def integrated(s):
        return LOW**(-s)+10*LOW**(1-s)/(s-1)

    medium = 4/K*(10*(HIGH-LOW)*1.106e-15+.47*integrated(1.25)+.43*integrated(1.5))
    assert medium < .003292
    assert F(3292, 10**6)+F(174, 10**6)*F(895, 100)+F(1, 10**6) < F(6, 1000)
    small = sum(F(1, q**(base[q]+1)*(q-1)) for q in odd_primes(8192)) + F(1, 8192)
    assert small < F(174, 10**6)
    print("medium, small and total error", medium, float(small), medium+float(small)*8.95+1e-6)


def benefit(d):
    a = max(LOW, K*d)
    if a >= HIGH:
        return 0
    main = (a+C*d)*HIGH*cap.lower_log(HIGH, a, cap.LOG_TWO)
    debit = C*d*1957*(SCALE//100)*(HIGH-a)
    return max(0, (main-debit)//(a*HIGH))


def integral():
    constant = (Q-4)*SCALE//(Q-1)
    reciprocal = SCALE
    count = 0
    for q in odd_primes(Q):
        constant = constant*(q-2)//(q-1)
        reciprocal += (SCALE+q-2)//(q-1)
        count += 1
    assert 1000*reciprocal < 3713*SCALE and F(reciprocal, SCALE)+F(3, Q-1) < 4
    print("odd primes, constant, reciprocal upper", count, constant/SCALE, reciprocal/SCALE)
    total = 0
    trial = list(odd_primes(isqrt(BOUND)))
    for d in range(2, BOUND+1, 2):
        m = d
        while m%2 == 0:
            m //= 2
        weight = constant
        for q in trial:
            if q*q > m:
                break
            if m%q == 0:
                weight = weight*(q-1)//(q-2)
                while m%q == 0:
                    m //= q
        if m > 1:
            weight = weight*(m-1)//(m-2)
        total += (weight//d)*benefit(d)
    print("directed at scale 10^48", total, total/SCALE**2)
    assert 1000*total > 1740*SCALE**2 and abs(total/SCALE**2-1.740187) < .000005
    cap_rate = 1795000
    assert 17*cap.LOG_TWO*cap_rate*cap.exp_lower(F(1711, 1000)) > TOP*SCALE
    print("multiplier, three-slot union", cap_rate, float(3*cap_rate*NOMINAL))
    assert 3*cap_rate*NOMINAL < F(1, 2)


def radical_subsets(primes):
    for size in range(len(primes)+1):
        yield from combinations(primes, size)


def large_sieve():
    trials = intervals = densities = 0
    for v in (12, 36, 60, 120, 210, 420):
        law = Counter(gcd(u-1, v) for u in range(v) if gcd(u, v) == 1)
        for d, count in law.items():
            for ell in (43, 47):
                h = d*ell
                phi_d = sum(gcd(j, d) == 1 for j in range(d))
                for limit in (11, 17, 31):
                    primes = (2, *odd_primes(limit))
                    omega, g, correction = {}, {}, {}
                    for q in primes:
                        residues = {j for j in range(q)
                                    if (1+h*j)%q == 0 or ((v//d)%q == 0 and j == 0)}
                        omega[q] = int(h%q != 0)+int((v//d)%q == 0)
                        assert len(residues) == omega[q] < q
                        g[q] = F(omega[q], q-omega[q])
                        delta = g[q]-(F(1, q-1) if h%q else 0)
                        if (v//d)%q == 0:
                            correction[q] = delta*(F(q-1, q) if h%q else 1)
                            assert correction[q] == F(1, q-2 if h%q else q-1)
                        else:
                            assert delta == 0
                    factor = prod(1+c for c in correction.values())
                    assert F(1, phi_d)/factor == F(count, sum(law.values()))
                    densities += 1
                    exact = F(0)
                    for b in range(1, limit+1):
                        if all(b%(q*q) for q in primes):
                            exact += prod(g[q] for q in primes if b%q == 0)
                    expanded = fsum(float(prod(correction[q] for q in subset))*log(limit/prod(subset))
                                    for subset in radical_subsets(correction))
                    closed = float(factor)*(log(limit)-fsum(float(c/(1+c))*log(q)
                                                            for q, c in correction.items()))
                    assert abs(expanded-closed) < 1e-12
                    phi_h = phi_d*(ell-1)
                    assert float(exact) >= phi_h*closed/h-1e-12
                    trials += 1
                    primorial = prod(primes)
                    for start, length in ((0, 81), (45, 1000)):
                        allowed = sum(gcd(h*j+1, primorial) == 1 and gcd(v, h*j) == d
                                      for j in range(start, start+length))
                        assert allowed*exact <= length-1+limit*limit
                        intervals += 1
    print("unit densities, expanded sums, intervals", densities, trials, intervals)


def lifts():
    tests = differences = 0
    for p in odd_primes(79):
        order = next(i for i in range(1, p) if pow(-2, i, p) == 1)
        for v, sign in ((-21, -1), (59, 1), (94, 1)):
            hits = [int((x**4+sign*x**3+v*x*x+1)%p == 0)
                    for x in (pow(-2, i, p) for i in range(order))]
            for w, copies in ((2, 3), (6, 4), (10, 7), (12, 5)):
                for b in (0, 1, 2, 3):
                    coarse = sum(hits[(b+w*i)%order] for i in range(order))
                    fine = [sum(hits[(b+w*j+w*copies*i)%order] for i in range(order))
                            for j in range(copies)]
                    assert sum(fine) == copies*coarse
                    tests += 1
                    differences += max(fine) != min(fine)
    assert differences
    print("uniform lifts, unequal fixed lifts", tests, differences)


if __name__ == "__main__":
    base = cap.census()
    constants(base)
    integral()
    large_sieve()
    lifts()
