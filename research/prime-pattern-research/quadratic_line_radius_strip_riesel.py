"""Riesel interval arithmetic, Eisenstein parity and two fixed-trace controls."""

from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from fractions import Fraction as F
from math import gcd, isqrt

from quadratic_line_radius_strip_dense import EDGE, LOG_LEVEL, PAIR, floor_interval
from quadratic_line_radius_strip_ternary_line import (
    EPS, SLOTS, SQUARE, Y, log_interval, median, pairs, trial, wheel,
)


A = 166_096_406


def bounds():
    # wheel() prints bit bounds for P/3. Its totient ratio includes 2 and 3.
    vlo, vhi = wheel()
    l2, h2 = log_interval(3)
    l54, h54 = log_interval(9)
    assert (2*A-1)*l2 > 100_000_000*(3*h2+h54)
    assert 2*A*h2 < 100_000_001*(3*l2+l54)
    assert A-49_000_000-3 > 117_000_001
    assert A-48_000_000-1 < 119_000_000
    assert 1/vlo < F("31.01")
    single = 1/(vlo*LOG_LEVEL*l2)
    assert single+EDGE < F("8.14e-7") and 2*single**2+EDGE < PAIR
    assert 117_000_000-256 > 116_999_700
    small = 2*(1+EPS)*(F(4, 25*Y)+F(1, Y*Y-1))/(vlo*116_999_700*l2)
    assert 111_000_000-117_000_000 < -150
    assert 2+2*A-2*111_000_000-117_000_000 < -150
    total = small+F(1, 2**128)+F(2, 2**150)
    charge = SLOTS*total*(1+EPS)
    assert charge < F("4e-8")
    print("Composite per index and debit", float(total), float(charge))
    lo = 1/(vhi*2*A*h2)
    hi = 1/(vlo*(2*A-1)*l2)
    print("Modeled density and per 2^23", float(lo), float(hi),
          float(SLOTS*lo), float(SLOTS*hi))
    return median(hi), median(lo)


def costs(trials):
    bits = A-1
    tail = A-2
    squares = 2*bits+tail
    assert squares == 3*A-4
    primary = 4*bits+2*tail
    replay = 4*bits+tail
    slots = 2047*4096
    conditional, _ = floor_interval(F(".87"), 12, 11)
    assert conditional > F(".51") and slots < SLOTS
    print("Conditional floor, direct trials", float(conditional), trials)
    print("Squares, primary and replay linear operations", squares, primary, replay)
    for linear in (F(0), F(1, 1000)):
        first = squares*SQUARE+primary*linear
        second = squares*SQUARE+replay*linear
        free = 290*86400-first-second-F(slots, 1000)
        years = [(n*first+second+75*86400+F(n, 1000))/(365*86400) for n in trials]
        print("Linear seconds, path days, seconds/reply, seconds/visit, direct years",
              float(linear), round(float(first/86400), 6), round(float(second/86400), 6),
              free//23, free//2059, *(round(float(t), 1) for t in years))


def half_ladder(a, k, n):
    x, y = 2, 7
    for bit in bin(k)[3:]:
        middle = ((y-x)**2+1) % n
        if bit == "0":
            x, y = (2*x*x-1) % n, middle
        else:
            x, y = middle, (2*y*y-1) % n
    for _ in range(a-2):
        x = (2*x*x-1) % n
    return x


def trace_ladder(a, k, n):
    v, w = 4, 14
    for i in reversed(range(k.bit_length()-1)):
        value = (w-v)**2 % n
        odd = ((value+(value & 1)*n)//2+2) % n
        if k >> i & 1:
            v, w = odd, (w*w-2) % n
        else:
            v, w = (v*v-2) % n, odd
    for _ in range(a-2):
        v = (v*v-2) % n
    return v


def ring_trace(n):
    def multiply(left, right):
        x, y = left
        z, w = right
        return (x*z+3*y*w) % n, (x*w+y*z) % n

    exponent = (n+1)//4
    value, power = (1, 0), (2, 1)
    while exponent:
        if exponent & 1:
            value = multiply(value, power)
        power = multiply(power, power)
        exponent //= 2
    return 2*value[0] % n


def mark(n):
    count = 0
    for v in range(1, isqrt(n//3)+1, 2):
        square = n-3*v*v
        root = isqrt(square)
        count += root % 4 == 2 and root*root == square
    return count % 2


def square_case(n):
    for f in range(1, isqrt(n)+1, 2):
        p, rem = divmod(n, f*f)
        if not rem and trial(p):
            power = 0
            while f % p == 0:
                power += 1
                f //= p
            return power % 2 == 0
    return False


def controls():
    limit = 32768
    odds = [i*i for i in range(1, isqrt(limit)+1, 2)]
    wrong = Counter(x+2*y+4*z for z in odds if 4*z < limit
                    for y in odds if 2*y+4*z < limit
                    for x in odds if x+2*y+4*z < limit)
    stats = Counter()
    first = {}
    for n in range(7, limit, 24):
        flag, prime = mark(n), trial(n)
        assert flag == pairs(n) % 2 == square_case(n)
        assert not prime or flag
        stats["tested"] += 1
        stats["prime"] += prime
        stats["false"] += flag and not prime
        if wrong[n] % 2 != prime:
            key = "D7 miss" if prime else "D7 false"
            stats[key] += 1
            first.setdefault(key, n)
    assert len(first) == 2
    print("Small marker and D7 control", dict(stats), first)


def miniature(a, stats):
    d, p = 2**a, 105
    k0 = 2*pow(d, -1, p) % p
    step, c = d*p, d*k0-1
    first = (d*d//2-c)//step+1
    last = (d*d-1-c)//step
    labels = [c+step*h for h in range(first, last+1)]
    assert labels == [d*k-1 for k in range(d//2+1, d) if (d*k-2) % p == 0]
    flags = []
    for n in labels:
        k = (n+1)//d
        assert gcd(n, step) == 1 and n % 24 == 7 and k.bit_length() == a
        prime, bit = trial(n), mark(n)
        assert bit == pairs(n) % 2 and (not prime or bit)
        answer = ring_trace(n)
        assert 2*half_ladder(a, k, n) % n == trace_ladder(a, k, n) == answer
        assert (answer == 0) == prime
        flags.append(bit)
        stats["labels"] += 1
        stats["even K"] += k % 2 == 0
        stats["prime"] += prime
        stats["false"] += bit and not prime
    table = defaultdict(list)
    for u in range(1, d//2, 2):
        table[4*u*u % step].append(4*u*u)
    norms = sorted(x+3*v*v for v in range(1, d, 2)
                   for x in table.get((c-3*v*v) % step, ()))

    def coefficient(i, j):
        return (bisect_right(norms, labels[j-1])-bisect_left(norms, labels[i])) % 2

    for width in (1, 2, 4, 8):
        for start in range(len(labels)-width+1):
            left, right = start, start+width
            answer = coefficient(left, right)
            assert answer == sum(flags[left:right]) % 2
            stats["windows"] += 1
            if answer:
                while right-left > 1:
                    mid = (left+right)//2
                    if coefficient(left, mid):
                        right = mid
                    else:
                        left = mid
                assert flags[left]
                stats["odd"] += 1


if __name__ == "__main__":
    costs(bounds())
    controls()
    for exponents in (range(5, 11), range(11, 14)):
        totals = Counter()
        for exponent in exponents:
            miniature(exponent, totals)
        print("Interval controls", exponents, dict(totals))
