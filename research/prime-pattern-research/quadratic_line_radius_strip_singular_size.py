"""Small exact controls and logarithmic budgets for singular progression centers."""

from fractions import Fraction as F
from math import ceil, isqrt

from quadratic_line_radius_strip_cubic_proof import log_bounds
from quadratic_line_radius_strip_ternary_line import SQUARE, log_interval
from structure import primes_through


P = 37
LARGE = 51_200_101
BASE = 69_863_443
DEEP = 89_470_000
SMALL_B = 104_795_158
LARGE_B = 104_795_152
BLOW, BHIGH = F(".00517997"), F(".00517999")
XLOW, XHIGH = F("18.7268"), F("18.7270")
L2, U2 = log_interval(3)
L3, U3 = log_interval(2)
L54, U54 = log_interval(9)
LLO = 99_999_999*(3*L2+L54)
LHI = 99_999_999*(3*U2+U54)


def log_range(value):
    """Normalize a positive rational to [1,2) before applying the log series."""
    value = F(value)
    shift = value.numerator.bit_length()-value.denominator.bit_length()
    if value < F(2)**shift:
        shift -= 1
    lo, hi = log_bounds(value/F(2)**shift)
    return lo+min(shift*L2, shift*U2), hi+max(shift*L2, shift*U2)


def ratio_bounds(b, low, high):
    l7, h7 = log_range(7)
    assert log_range(low)[1] < (2*b+1)*L3+2*l7-LHI
    assert (2*b+1)*U3+2*h7-LLO < log_range(high)[0]


def final_odd(center, step):
    root = isqrt((center-1)//step)
    return root if root % 2 else root-1


def retained(last, p):
    return (last+1)//2-(last//p+1)//2


def geometry():
    assert 332_192_806*U2 < LLO < LHI < 332_192_807*L2
    assert log_range(XLOW)[1] < 209_590_328*L3-LHI
    assert 209_590_328*U3-LLO < log_range(XHIGH)[0]
    ratio_bounds(SMALL_B, BLOW, BHIGH)
    assert 64*BHIGH*XHIGH/9 < 1
    assert 21**2*9*BLOW > XHIGH
    assert 61**2*BLOW > XHIGH
    assert pow(13, 3, 7) not in (1, 2, 4)
    assert pow(P, 3, 7) == 1
    feasible = []
    for r in range(P, 60, 2):
        last = r-2 if r % P == 0 else r
        if 1+last*last*BLOW > XHIGH or ((r+2)**2-last**2)*BHIGH < 1:
            continue
        low = max(BHIGH*(r*r-P*P), 1+BLOW*(last*last-P*P),
                  1+BHIGH*(last*last-P*P))
        high = min(BLOW*((r+2)**2-P*P), XLOW-BHIGH*P*P)
        assert high-low > F(".01")
        feasible.append((r, retained(r, P)))
    print("Last odd and retained", feasible)
    assert feasible == [(37, 18), (49, 24), (51, 25), (53, 26), (55, 27), (57, 28)]
    for r, lo, hi in ((37, F(".36"), F(".49")), (57, F("10.81"), F("10.90"))):
        last = r-2 if r == 37 else r
        assert lo > (r*r-P*P)*BHIGH and hi < ((r+2)**2-P*P)*BLOW
        assert min(lo+(P*P-last**2)*b for b in (BLOW, BHIGH)) > 1
        assert hi+P*P*BHIGH < XLOW
        print("Source and center ratios", r, float(lo+P*P*BLOW), float(hi+P*P*BHIGH))
    assert F("10.81") > XHIGH/2
    low, high = F("9.74703e-9"), F("9.74705e-9")
    ratio_bounds(LARGE_B, low, high)
    assert all(LARGE % i for i in range(2, isqrt(LARGE)+1))
    assert LARGE % 24 == 13 and LARGE % 7 == 1
    assert 4*(LARGE+1)*low > F("1.2")
    assert XHIGH*3**10 < LARGE**2*low < LARGE**2*high+2 < XLOW*3**13
    assert 25_551_000 < LARGE**2*low < LARGE**2*high+2 < 25_552_000
    print("Large pivot count and center ratios", retained(LARGE, LARGE),
          float(LARGE**2*low+1), float(LARGE**2*high+2))
    assert DEEP*U3 < 141_806_596*L2
    assert 141_806_596+24_286_631+29+28*50 < 166_096_354-1600
    assert DEEP <= 2*LARGE_B+1
    assert XHIGH/9 < P**2*BLOW
    for p, b in ((P, SMALL_B), (LARGE, LARGE_B)):
        assert p % 16 == 5 and b % 2 == 0
        assert (p**3 + 147*pow(9, b, 16)*p*p) % 16 == 8


def prices():
    for cap, minimum in ((XHIGH, BASE), (25_552_000, BASE+4)):
        top = LHI+log_range(cap)[1]
        assert top < 3*minimum*L3
        for a in (minimum, DEEP):
            width = ceil(top/L2)
            k = ceil((top-2*L2-a*L3)/L2)
            f = ceil((top-2*L2-L3)/L2)
            square = SQUARE*max(F(1), F(width, 332_192_811))
            for ratio in (1, F(3, 2), 2):
                test = (2*k+a-1+ratio*(a-1))*square
                replay = min(2*f, k+a+1+ratio*(k+a-2))*square
                slots = 28 if minimum == BASE else retained(LARGE, LARGE)
                remaining = (365-75)*86400-F(slots, 1000)-test-replay
                print("Width, exponent, k, f, ratio, path and joint days, spare s",
                      width, a, k, f, float(ratio), round(float(test/86400), 4),
                      round(float((test+replay)/86400), 4), int(remaining))


def extra_primes():
    """Return q and s=y/H mod q² giving valuation one at each selected t."""
    small = primes_through(5800)
    choices = {}
    q = 2**24
    for t in range(1, 58, 2):
        if t == P:
            continue
        value = -3*P*(P*P-t*t)
        while True:
            q += 1
            if q % 12 != 11 or any(q % r == 0 for r in small if r*r <= q):
                continue
            if pow(value, (q-1)//2, q) == 1:
                break
        assert q < 2**25
        s = pow(value, (q+1)//4, q)*pow(P, -2, q) % q
        if (P**3*s*s+3*(P*P-t*t)) % (q*q) == 0:
            s += q
        assert (P**3*s*s+3*(P*P-t*t)) % q == 0
        assert (P**3*s*s+3*(P*P-t*t)) % (q*q) != 0
        choices[t] = q, s
    print("Extra primes", len(choices), min(q for q, _ in choices.values()), q)
    return choices


def miniature(choices):
    b = 3300
    a = (2*b+22)//3
    h = 7*3**b
    step = 3*h*h
    minimum = 193*step
    d = 3**a
    root, precision = 1, 1
    while precision < a:
        precision = min(2*precision, a)
        power = 3**precision
        root = root*(3-P**3*root*root)*((power+1)//2) % power
    congruences = [(8, 1), (d, root), (7, 3), (P, 1)]
    for q in (5, 11, 13, 17, 19):
        eta = next(i for i in range(1, q) if pow(9+3*P*i*i, (q-1)//2, q) == q-1)
        congruences.append((q, h*eta))
    congruences.extend((q*q, h*s) for q, s in choices.values())
    y0, period = 0, 1
    for modulus, residue in congruences:
        y0 += period*((residue-y0)*pow(period, -1, modulus) % modulus)
        period *= modulus
    for last, lo, hi in ((37, 36, 49), (57, 1081, 1090)):
        bottom = isqrt(lo*minimum//(100*P**3))+1
        y = bottom+(y0-bottom) % period
        source = P**3*y*y
        assert lo*minimum < 100*source < hi*minimum
        center = source+step*P*P
        assert center % 16 == 8
        assert center < d**3 and final_odd(center, step) == last
        assert final_odd(center//(P*P), step) == 1 and y % P
        labels = [(t, center-step*t*t) for t in range(1, last+1, 2) if t % P]
        assert len(labels) == retained(last, P)
        for t, n in labels:
            q, _ = choices[t]
            assert minimum <= n < d**3 and n % d == 1 and n % 8 == 5 and n % 7 == 2
            assert all(n % r for r in primes_through(19)) and n % P
            assert n % q == 0 and n % (q*q) != 0 and (n//q) % 3 == 2
        print("Reduced wheel, last, count, center bits", last, len(labels), center.bit_length())


def grid():
    tests = 0
    for p in (13, 37):
        for r in range(1, 102, 2):
            for step in range(1, 14):
                for gap in (1, 2, 4*step*(r+1)):
                    center = step*r*r+gap
                    assert final_odd(center, step) == r
                    labels = [center-step*t*t for t in range(1, r+1, 2) if t % p]
                    assert len(labels) == retained(r, p)
                    last = r-2 if r % p == 0 else r
                    assert min(labels) == center-step*last*last <= 8*step*r
                    tests += 1
    print("Integer endpoint checks", tests)


if __name__ == "__main__":
    geometry()
    prices()
    grid()
    miniature(extra_primes())
