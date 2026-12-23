"""Finite GRH implication for a TF25 progression, with toy exact controls."""

from collections import Counter
from fractions import Fraction as F
from math import ceil, isqrt, prod

from quadratic_line_radius_strip_cubic_proof import trace
from quadratic_line_radius_strip_ternary_line import (
    SLOTS, SQUARE, log_interval, median, pairs, positive, wheel,
)
from structure import primes_through

A = 69_863_443
POWER = 3*A-1
HEIGHT = 172_461_868
LEVEL = 86_000_000
EPS = F(1, 2**120)
DEBIT = F(1, 10**7)+F(1, 2**104)
GRID = 2**100


def population():
    lo2, hi2 = log_interval(3)
    lo3, hi3 = log_interval(2)
    _, hi54 = log_interval(9)
    assert POWER == 209_590_328
    assert POWER*lo3-hi2 > 99_999_999*(3*hi2+hi54)
    assert 332_192_810 < POWER*lo3/hi2 < POWER*hi3/lo2 < 332_192_811
    assert 110_730_937 < A*lo3/hi2 < A*hi3/lo2 < 110_730_938
    vlo, vhi = wheel()
    # Numbers of bits in m and the population, with an extra unit for rounding.
    upper = 110_730_938+49_000_000+3
    lower = 110_730_937+48_000_000+3
    assert 332_192_810-upper-1 == HEIGHT
    assert 332_192_811-lower < 174_000_000
    assert (POWER-A)*lo3/hi2-2 > 221_461_871
    assert (POWER-A)*hi3/lo2-2 < 221_461_872
    # Two sqrt(X) log(X) errors relative to the lower main term.
    assert POWER*hi3 < 2**28 and 4+upper+56-166_096_405 < -6_000_000
    assert 104_795_164*lo3/hi2+48_000_000 > 166_096_406
    rho_lo = (1-EPS)/(vhi*POWER*hi3)
    rho_hi = (1+EPS)/(vlo*(POWER*lo3-hi2))
    print("Normalized density under GRH", float(SLOTS*rho_lo), float(SLOTS*rho_hi))
    assert SLOTS*rho_lo > F("1.1219496") and SLOTS*rho_hi < F("1.1296183")
    return rho_lo, rho_hi


def sieve():
    lo2, _ = log_interval(3)
    assert (1+LEVEL)**2 < 2**54
    assert 2*LEVEL+54+120 < HEIGHT-1
    assert 2**22 < 2**25 and HEIGHT-1 > 120+22
    pair = 2*(31/(LEVEL*lo2))**2+EPS
    bound = 2**25
    tail = 48*(F(1, bound**2)+F(1, 210*bound))
    small = 62*(1+EPS)*tail/((HEIGHT-120)*lo2)
    assert 166_096_406-HEIGHT < -120
    false = SLOTS*(small+F(1, 2**60)+EPS)*(1+EPS)
    assert false < F(1, 10**7)
    print("Two positions, union false bound", float(pair), float(false))
    return pair


def certificate(rho, pair, bits):
    size = 2**bits
    g = size*(rho-EPS)-size*(size-1)*pair
    if g <= 0:
        return F(0)
    assert g < F(1, 2)
    # The exponents in the miss probability are 1,2,4,... in reverse order.
    value = ceil(GRID*(1-2*g))
    miss = F(1)
    for _ in range(23-bits):
        miss *= F(GRID+value, 2*GRID)
        value = -((-value*value)//GRID)
    return 1-miss-DEBIT


def schedule(rho_lo, rho_hi, pair):
    assert rho_hi*2**21+EPS < F(1, 2)  # for larger windows there is only one draw
    for rate in (F(".87")/SLOTS, F("1.10")/SLOTS, rho_lo):
        floors = [certificate(rate, pair, bits) for bits in range(23)]
        bits = max(i for i, floor in enumerate(floors) if floor >= F(1, 2))
        print("Mean, largest width, success, next, independent",
              float(rate*SLOTS), 2**bits, float(floors[bits]),
              float(floors[bits+1]), float(floors[0]))
    low, high = 0, 2_000_000
    while high-low > 1:
        mid = (low+high)//2
        if certificate(F(mid, 10**6*SLOTS), pair, bits) >= F(1, 2):
            high = mid
        else:
            low = mid
    starts = 2**(23-bits)-1
    print("Sufficient millionths, starts, slots, interval visits, randomness bytes",
          high, starts, starts*2**bits, starts+bits, starts*((174_000_000+128)//8))
    return starts+bits


def pricing(rho_lo, rho_hi, visits):
    trials = median(rho_hi), median(rho_lo)
    print("Direct median range", trials)
    kbits = 221_461_872
    # One initial square, two per remaining bit, two doubles, then a-1 triples.
    squares = 1+2*(kbits-1)+2+A-1
    products = A-1
    # The last bit of the index is zero, so only the final doubling is needed.
    replay = 2*332_192_809-2
    assert (POWER-1)*log_interval(2)[1] < 332_192_809*log_interval(3)[0]
    for ratio in (1, F(3, 2), 2):
        first = (squares+ratio*products)*SQUARE
        second = replay*SQUARE
        free = 290*86400-first-second-F(SLOTS, 1000)
        years = [((first+F(1, 1000))*n+second+75*86400)/(365*86400) for n in trials]
        print("M/S, proof days, replay days, seconds per reply and visit, direct years",
              float(ratio), float(first/86400), float(second/86400), free//23,
              free//visits, *(round(float(v), 3) for v in years))


def divisor_count(n, primes):
    count = 1
    for p in primes:
        if p*p > n:
            break
        exponent = 0
        while n % p == 0:
            n //= p
            exponent += 1
        count *= exponent+1
    return count*(2 if n > 1 else 1)


def small():
    primes = primes_through(isqrt(3**26))
    stats = Counter()
    for a in range(5, 10):
        X, D = 3**(3*a-1), 3**a
        extra = prod((11, 13, 17)[:max(0, a-6)])
        step = 8*35*D*extra
        for r in range(1, 5):
            offset, = [1+4*D*extra*k for k in range(1, 70, 2)
                       if (1+4*D*extra*k) % 7 == 2 and (1+4*D*extra*k) % 5 == r]
            start = X//2+1+(offset-X//2-1) % step
            assert start-step <= X//2 < start
            labels = range(start, X, step)
            assert abs(2*step*len(labels)-X) < 2*step
            stats["populations"] += 1
            stats["labels"] += len(labels)
            flags = []
            marks = []
            for n in labels:
                divisors = divisor_count(n, primes)
                prime = divisors == 2
                K = (n-1)//(4*D)
                t = (K+D//2) % D-D//2
                c = (K-t)//D
                discriminant = t*t-c
                good = not c or discriminant < 0 or isqrt(discriminant)**2 != discriminant
                result = trace(a, K, n, (3*n-13)//7)
                assert (result == n-1 and good) == prime
                count = divisors//2
                if a <= 6 or n in (labels[0], labels[-1]):
                    assert count % 2 == positive(n, 4) % 2
                    stats["representation checks"] += 1
                if a <= 6:
                    assert count % 2 == pairs(n) % 2
                flags.append(int(prime))
                marks.append(count % 2)
                stats["prime"] += prime
                stats["false"] += count % 2 and not prime
                stats["discriminant exclusions"] += not good
            for width in (1, 2, 4, 8):
                starts = len(labels)-width+1
                if starts <= 0:
                    continue
                counts = [sum(flags[i:i+width]) for i in range(starts)]
                odd = sum(value % 2 for value in counts)
                ordered = sum(value*(value-1) for value in counts)
                assert odd >= sum(counts)-ordered
                assert ordered == 2*sum(
                    flags[i+j]*flags[i+k] for i in range(starts)
                    for j in range(width) for k in range(j))
                assert sum(counts) >= width*(sum(flags)-width+1)
                changed = sum((sum(marks[i:i+width])-v) % 2 for i, v in enumerate(counts))
                assert changed <= width*(sum(marks)-sum(flags))
                stats["windows"] += starts
                stats["ordered pairs"] += ordered
                stats["odd"] += odd
                stats["changed"] += changed
    print("Controls", dict(stats))


if __name__ == "__main__":
    density = population()
    costs = sieve()
    budget = schedule(*density, costs)
    pricing(*density, budget)
    small()
