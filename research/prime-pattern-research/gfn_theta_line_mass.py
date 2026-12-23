"""Independent parity-tree optimization and rational price audit for one line."""

from decimal import Decimal, localcontext
from fractions import Fraction as F
from math import gcd

N = 1 << 22
RAW = 5_510_000
STEP = 1 << 23
DENSITY = F("1.781072417990197")/333192839
ALLOWED = F(".0040042001")
TARGET = F(".500087571661")


def optimize_two(m, p):
    """Weight each support directly and optimize both second-level queries."""
    a, b = p.numerator, p.denominator
    supports = range(1 << m)
    weights = [a**s.bit_count()*(b-a)**(m-s.bit_count()) for s in supports]
    parity = [[(s & query).bit_count() % 2 for s in supports] for query in supports]
    chosen = [[s for s in supports if (s >> j) & 1] for j in range(m)]
    best = 0
    for first in parity:
        by_branch = [0, 0]
        for second in parity:
            leaf = [0]*4
            for hits in chosen:
                scores = [0]*4
                for s in hits:
                    scores[2*first[s]+second[s]] += weights[s]
                for k, value in enumerate(scores):
                    if value > leaf[k]:
                        leaf[k] = value
            for bit in (0, 1):
                by_branch[bit] = max(by_branch[bit], leaf[2*bit]+leaf[2*bit+1])
        best = max(best, sum(by_branch))
    return F(best, b**m)


def controls():
    for m in (4, 6):
        for p in (F(1, 100), F(1, 8), F(1, 4), F(3, 4)):
            direct = optimize_two(m, p)
            descent = 1-(1-p)*(1-(1-2*p)**4)/(8*p)
            if p <= F(1, 4):
                assert direct == descent
            else:
                assert direct > descent
            print("M, p, optimal, descent", m, p, direct, descent)


def bounds(p):
    """Exact outward fixed-point interval for the depth-22 optimum."""
    scale = 10**36
    low = (1-2*p)*scale//1
    high = low+1
    for _ in range(22):
        low = low*low//scale
        high = -(-high*high//scale)
    return tuple(1-(1-p)*(1-F(z, scale))/(2*N*p) for z in (low, high))


def charges(bits, count, mass, wheel):
    start = 1 << (bits-23)
    if wheel:
        assert sum(gcd(1+STEP*k, 105) == 1 for k in range(105)) == 48
        u = 48*(F(1, (start-1)**2)+F(1, 105*(start-1)))
        square = 48*(F(1, start**2)+F(1, 105*start))/STEP
    else:
        u = F(1, start-2)
        square = F(1, STEP*(start-1))
    return 2*mass**2*u/(1-u)+count*square


def independent_audit():
    for bits in (35, 36, 37):
        for rho in (F(1), F(".99")):
            p = DENSITY*bits*rho
            assert N*p <= 1 and RAW*p <= F("1.2")
            low, high = bounds(p)
            assert high-low < F(1, 10**25)
            coarse = charges(bits, RAW, RAW*p, False)
            adjusted = charges(bits, RAW, RAW*p, True)
            assert adjusted < coarse
            ceiling = high+adjusted
            if bits == 35:
                assert high+coarse < F(1, 2)
            elif bits == 36:
                assert low-adjusted > F(1, 2)
                assert ceiling-ALLOWED < F(1, 2)
            else:
                assert low-adjusted-ALLOWED > TARGET
            print("Bits, density, mean, optimum floor, coarse and wheel ceilings, score ceiling",
                  bits, rho, down(N*p), down(low), up(high+coarse), up(ceiling), up(ceiling-ALLOWED))


def sufficient():
    top = F("1.2")
    debit = charges(37, N, top, False)+ALLOWED
    for rho in (F(1), F(".99")):
        t = N*DENSITY*37*rho
        for cap in (F(".34"), F(".354")):
            assert cap*top**2 < 1 and cap*top < 1
            exponent = t-cap*t*t/2
            term = total = F(1)
            for j in range(1, 21):
                term *= exponent/j
                total += term
            floor = 1-1/total-debit
            assert floor > TARGET
            print("Density, quadratic cap, coarse score floor", rho, cap, down(floor))


def budget():
    last = 631_914_000_005+150*(RAW-1)
    with localcontext() as ctx:
        ctx.prec = 50
        value, base = Decimal(last << 40).ln(), Decimal(2).ln()
        lower = (value.next_minus()/base.next_plus()).next_minus()
        upper = (value.next_plus()/base.next_minus()).next_plus()
        assert int((N*lower).next_minus()) == int((N*upper).next_plus())
        bits = int(N*upper)+1
    plain = 40*N-1
    mixed = bits-2-plain
    print("Maximum bits, mixed, plain", bits, mixed, plain)
    for m, t in ((F(".006450033048"), F(".006313053088")),
                 (F(".007252794350"), F(".007198244317"))):
        check = F("58.055971")+F("21.21948519")+3*F("32.161051")
        retry = 4625+F("1.05")*(2**20*m+check)
        proof = mixed*m+plain*t+F("51851.492421711598")+8*retry
        fixed = proof+10800+F("2911279.907665")+60+30
        left = 31557600-fixed
        print("Fixed, annual free, per call, per visit", up(fixed),
              down(left), down(left/22), down(left/5498425))


def down(value):
    n = value*10**12//1
    return f"{n//10**12}.{n%10**12:012d}"


def up(value):
    return down(F(-(-value*10**12//1), 10**12))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable exact checks")
    controls()
    independent_audit()
    sufficient()
    budget()
