"""A two-prime remainder for truncated small-prime tests on ordinary panels."""

from collections import Counter
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations_with_replacement, product
from math import comb, gcd, isqrt, prod

import prime_norm_window_wheel_caps as caps


getcontext().prec = 65
R = caps.R
SHIFT = 192
LOG2 = D(2).ln()
LOGX = 2*R*LOG2
MIN_BITS = (2*R+1)//3+1
PAD = 1+D(2)**(SHIFT+21-240)
P0, P1 = caps.PL, caps.PU
Q = D(2)**63
COUNT = 2*Q/(2*Q).ln()-D("1.25506")*Q/Q.ln()
WEIGHT = D("1.00001")*((R+SHIFT+64)//63)/COUNT
ABS_ERROR = 2*WEIGHT+5/Q
RMS_ERROR = 2*WEIGHT.sqrt()+5/Q
EXCEPTIONS = D(2)**-27+D(2)**-215+D(2)**-70
DEBITS = caps.ERRORS+caps.PAD+EXCEPTIONS


def analytic_checks():
    assert 3*MIN_BITS > 2*R+1
    assert 110730965+4+48402916+R+SHIFT-1-2*R > -7000000
    assert 110730965+5+48402918+20 < 160000000
    assert 160000000*LOG2+8 < 2**27
    assert 6*2**28*2**27+2**30 < 2**58
    assert 7000072*LOG2/2**27 < D(".04")
    # Mellin integration of the two smooth weights, before the 2π factors.
    assert 2*(D("1.04")**2*(4+4*70*LOG2)+35) < 2**10
    assert 2*(D("1.04")*(1+2*28*LOG2)+33) < 2**8
    assert 2*R/D(2)**28-(SHIFT-1)+116+10+8-5 < -60
    assert 20/LOGX+2/LOGX+D(2)**-60/P0 < D("1e-6")
    assert (1-2*COUNT/Q)**4096+3*8193*2*Q/D(2)**166+caps.N*D(2)**-86 < D(2)**-59
    # Small-prime reciprocal bound and a union bound on 120 or more divisors.
    assert (D(R)/25).ln()+D(".01") < 16
    fraction = 1-D(42)*(2*R+1)/(120*144000000)
    many = caps.N/fraction*(D(16)**42/prod(range(79, 121))+D(2)**-1000)
    assert 144000000+1000 < R+240 and many < D(2)**-70
    print("cube root", MIN_BITS, "rounding", float(ABS_ERROR), float(RMS_ERROR),
          "many-prime debit", float(many))


@lru_cache(maxsize=512)
def constants(bits):
    upper = P1*(1+(D(2*R-bits)/bits).ln()+D("1e-6"))
    mixed = PAD*(P1*upper+ABS_ERROR*(P1*upper).sqrt())
    return upper, mixed, RMS_ERROR*(upper*PAD).sqrt()


def floor(g, bits, scalar):
    length = min(caps.LENGTH, caps.N//g)
    assert MIN_BITS <= bits <= R and 11 <= g <= 8192
    upper, mixed, rho = constants(bits)
    x = length*P0
    lost = (1+int(scalar))*comb(length, 2)*mixed
    success = x-lost
    assert success > 0
    prime_sd = length*(P1-P0+RMS_ERROR*(P1*PAD).sqrt())
    success_sd = (prime_sd+(prime_sd**2+4*x*lost).sqrt())/2
    rough_sd = length*rho
    bias = length*D(2)**(SHIFT-240)
    rate = length*upper+(x*bias+success_sd*rough_sd)/success
    assert 0 < rate < 1
    gross = success*(1-(1-rate)**g)/rate
    return gross-DEBITS, upper, lost, rate


def threshold(g, scalar):
    if floor(g, R, scalar)[0] < D(".5"):
        return None
    low, high = MIN_BITS-1, R
    while low+1 < high:
        middle = (low+high)//2
        if floor(g, middle, scalar)[0] < D(".5"):
            low = middle
        else:
            high = middle
    assert floor(g, high, scalar)[0] >= D(".5")
    assert low < MIN_BITS or floor(g, low, scalar)[0] < D(".5")
    return high


def prices():
    free = caps.YEAR-caps.CHARGED
    for scalar in (False, True):
        choices = [(threshold(g, scalar), g) for g in range(11, 121)]
        passing = [(b, g) for b, g in choices if b]
        best = min(passing)
        print("scalar", scalar, "best", best, "all-slot prices", float(free/caps.N))
        for bits, g in passing:
            if g not in (11, 12, 13, 14, 16, 32, 64, 120, best[1]):
                continue
            length = min(caps.LENGTH, caps.N//g)
            post, upper, lost, rate = floor(g, bits, scalar)
            previous = float(floor(g, bits-1, scalar)[0]) if bits > MIN_BITS else None
            tape = (R+240+4096*62+3*(g+1)*166+7)//8
            print(g, length, bits, float(post), previous,
                  "cube", float(floor(g, MIN_BITS, scalar)[0]), "tape", tape,
                  "ratio", float(upper/P0), "h,t", float(lost), float(rate),
                  "seconds", float(free/g))
        extended = {g: floor(g, MIN_BITS, scalar)[0] for g in range(120, 8193)}
        crossing = min(g for g, value in extended.items() if value >= D(".5"))
        assert extended[crossing-1] < D(".5")
        for g in sorted({crossing-1, crossing, crossing+1, 256, 512, 1024, 2048, 4096, 8192}):
            length = caps.N//g
            tape = (R+240+4096*62+3*(g+1)*166+7)//8
            print("endpoint", g, length, g*length, float(extended[g]), tape,
                  "common setup", float(free/g), "repeated", float((free-(g-1)*9400)/g))


def factors(n):
    result = []
    d = 2
    while d*d <= n:
        while n % d == 0:
            n //= d
            result.append(d)
        d += 1
    if n > 1:
        result.append(n)
    return result


def characters(modulus):
    if modulus == 5:
        return [{pow(2, j, 5): (1j)**(h*j) for j in range(4)} for h in range(4)]
    a, b = (3, 5) if modulus == 8 else (5, 7)
    return [{1: 1, a: x, b: y, a*b % modulus: x*y} for x, y in product((-1, 1), repeat=2)]


def clipped_coefficients(cutoff, degrees):
    coefficients = [0]*(cutoff+1)
    row = [0, 1]+[0]*(cutoff-1)
    for degree in range(1, degrees+1):
        nxt = [0]*(cutoff+1)
        for i in range(1, cutoff+1):
            for j in range(2, cutoff//i+1):
                nxt[i*j] += row[i]
        for index in range(2, cutoff+1):
            coefficients[index] += (-1)**(degree-1)*(60//degree)*nxt[index]
        row = nxt
    return coefficients


def records(stats):
    primes = [n for n in range(2, 1000) if factors(n) == [n]]
    # A squarefree product of five primes needs the fifth ordered power.
    assert clipped_coefficients(2310, 5)[2310] % 7200 == 0
    assert clipped_coefficients(2310, 4)[2310] % 7200 == 5760
    for count in range(121):
        assert (60*count % 7200 == 0) == (count in (0, 120))
        assert (60*count+30) % 60 != 0
    for cutoff in (5, 7, 11, 13, 19):
        coefficients = clipped_coefficients(cutoff, 5)
        for n in range(2, cutoff**3):
            fs = factors(n)
            if len(fs)-len(set(fs)) > 1:
                continue
            value = sum(coefficients[d] for d in range(2, cutoff+1) if n % d == 0)
            assert (value % 7200 == 0) == (min(fs) > cutoff)
            stats["logarithm"] += 1
            stats["square"] += len(fs) != len(set(fs))
        for modulus in (5, 8, 12):
            for residue in range(1, modulus):
                if gcd(residue, modulus) != 1:
                    continue
                end = min(1000, cutoff**3)
                actual = [n for n in range(2, end) if n % modulus == residue
                          and factors(n)[0] > cutoff and len(factors(n)) > 1]
                pairs = [p*q for p in primes if cutoff < p and p*p < end
                         for q in primes if q >= p and p*q < end and p*q % modulus == residue]
                assert sorted(pairs) == actual
                stats["progressions"] += 1
                stats["upper endpoint"] += any(isqrt(n)**2 == n for n in actual)
                group = characters(modulus)
                filtered = sum(chi[residue].conjugate()*chi.get(p % modulus, 0)
                               *chi.get(q % modulus, 0)
                               for chi in group for p in primes if cutoff < p and p*p < end
                               for q in primes if p <= q and p*q < end)
                assert filtered == len(group)*len(actual)
                stats["character sums"] += 1
        first = min(p for p in primes if p > cutoff)
        assert min(factors(first**3)) > cutoff and len(factors(first**3)) == 3
        stats["below cube"] += 1


def panel_checks(stats):
    # 0 is empty, 1 a prime, and 2 a composite that passed the small-prime test.
    tapes = list(product(range(3), repeat=3))
    laws = []
    for tape in tapes:
        active = [i for i, val in enumerate(tape) if val]
        scalar = sum(i+1 for i in active) % 8
        if len(active) == 1:
            assert scalar-1 == active[0]
        stats["false address"] += len(active) > 1 and 0 < scalar <= 3
        for order in (False, True):
            count = tape.count(1)
            chosen = bool(active and tape[active[0]] == 1 and (not order or len(active) == 1))
            lost = sum(tape[j] == 1 and bool(tape[i]) for i in range(3) for j in range(3)
                       if i < j or (order and i > j))
            assert 0 <= count-chosen <= lost
            stats["policies"] += 1
    for a, b in combinations_with_replacement(tapes, 2):
        hit = lambda t: next((v for v in t if v), 0)
        chance = F((hit(a) == 1)+(hit(b) == 1), 2)
        empty = F((hit(a) == 0)+(hit(b) == 0), 2)
        direct = F(sum(hit(x+y+z) == 1 for x, y, z in product((a, b), repeat=3)), 8)
        assert direct == chance*(1+empty+empty**2)
        laws.append((chance, empty, direct))
        stats["panel laws"] += 1
    for left, right in combinations_with_replacement(sorted(set(laws)), 2):
        p, q, actual = ((a+b)/2 for a, b in zip(left, right))
        stats["broken independence"] += actual < p*(1+q+q**2)
        stats["reverse inequality"] += actual > p*(1+q+q**2)


if __name__ == "__main__":
    observations = Counter()
    records(observations)
    panel_checks(observations)
    assert all(observations[name] for name in ("square", "upper endpoint", "false address",
                                               "below cube", "broken independence"))
    print(dict(observations))
    analytic_checks()
    prices()
