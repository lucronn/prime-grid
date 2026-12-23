"""Distance exceptions for dense trace-three certificates and two independent paths."""

from collections import Counter
from fractions import Fraction
from math import isqrt

from flint import fmpz


def difference_path(c, d, n):
    low, high = 3, 7
    for bit in bin(c)[3:]:
        middle = ((high-low)**2+2) % n
        even = ((low if bit == "0" else high)**2-2) % n
        low, high = (even, middle) if bit == "0" else (middle, even)
    for _ in range(d-2):
        low = (low*low-2) % n
    return low


def sum_replay(c, d, n):
    scale = pow(5, -1, n)
    offset = 2*scale % n
    left, right = -3*scale % n, -7*scale % n
    for shift in reversed(range(c.bit_length()-1)):
        center = (offset-pow(left+right, 2, n)) % n
        if c >> shift & 1:
            left, right = center, (offset-5*pow(right, 2, n)) % n
        else:
            left, right = (offset-5*pow(left, 2, n)) % n, center
    negative = 5*left % n
    for _ in range(d-2):
        negative = (2-pow(negative, 2, n)) % n
    return negative


def distance(x, modulus):
    return min(x % modulus, -x % modulus)


def periods():
    stats = Counter()
    for d in range(8, 17, 2):
        scale = 1 << d
        values = Counter((2*y*y-scale//4) % scale for y in range(scale))
        assert values[0] == 0
        for shift in range(d-3):
            limit = 1 << shift
            hits = 0
            for t in range(1, limit+1):
                valuation = (t & -t).bit_length()-1
                for count in (values[t], values[scale-t]):
                    if count:
                        assert valuation % 2 == 1
                        assert count <= 1 << (valuation//2+3)
                    hits += count
            assert hits < 16*limit
            stats["intervals"] += 1
            stats["nonempty"] += hits > 0
        stats["residues"] += scale
    print("Distance periods", dict(stats))


def toy(width):
    d = 2*width+10
    k = width+d
    scale = 1 << d
    r = k-d//2
    stats = Counter()
    for u in range(8):
        center = (2 << r)-105*u
        y = center << (d//2)
        skip = distance(2*center*center-scale//4, scale) <= 1 << (2*width+5)
        stats["discarded center choices"] += skip
        for v in (0, 1):
            for lag in (2, 3):
                top = isqrt(8 << (2*lag+2))
                for i in range(-top-1, top+2):
                    b = 27+90*v+(i << (width-lag))
                    x = 1+(b << (d-1))
                    n = 2*y*y-x*x
                    assert (n > 0) == (abs(i) <= top)
                    assert n % 3 and n % 5 and x % 4 == 1 and n % 8 == 7
                    assert (n % 5 in (2, 3)) == (x % 5 in (0, 1, 4))
                    if n <= 0 or n % 5 not in (2, 3):
                        continue
                    c = 2*center**2-b-(b*b << (d-2))
                    assert n+1 == c*scale and c % 2
                    valid = distance(c, scale) >= (c-1)//(scale-1)
                    stats["selected"] += 1
                    stats["distance failures"] += not valid
                    prime = bool(fmpz(n).is_prime())
                    if skip:
                        stats["discarded primes"] += prime
                        continue
                    assert valid
                    trace = difference_path(c, d, n)
                    replay = sum_replay(c, d, n)
                    assert (trace+replay) % n == 0 and (trace == 0) == prime
                    stats["certified comparisons"] += 1
                    stats["prime"] += prime
                    stats["negative x"] += x < 0
    assert stats["distance failures"] and stats["prime"] and stats["discarded primes"]
    print("Width", width, dict(stats))


def production():
    k = 166490646
    h = 2*k+3
    width = 48000000
    d = k-width
    r = k-d//2
    u_bits = r-75-2*(1 << 20)
    assert d % 2 == 0 and 2*width+5 < d-2 and u_bits <= d
    assert 3*(d-1) > h and (1+27*pow(2, d-1, 5)) % 5 == 0
    assert 2*width+12-u_bits < -100
    for lag, expected in ((22, 28471879), (21, 14235939), (20, 7117969)):
        step = 1 << (lag+1)
        top = isqrt(8*step*step)
        assert (Fraction(top, step)+Fraction(1, 1 << 60))**2+Fraction(1, 1 << 22) < (
            2*(2-Fraction(1, 1 << 75))**2)
        assert (Fraction(top+1, step)-Fraction(1, 1 << 60))**2 > 8
        residue = pow(2, k-lag-1, 5)
        slots = sum((top-j)//5+(top+j)//5+1 for j in range(5)
                    if j*residue % 5 in (0, 1, 4))
        assert slots == expected
    print("d, R, U, log2 distance debit per group", d, r, u_bits, 2*width+9-u_bits)
    prefix = h-d-1
    squares = 2*prefix+d-2
    work = (3*prefix+d-2, 6*prefix+d-2+16)
    print("Prefix, squares per path, linear operations", prefix, squares, work)
    for extra in (0, Fraction(1, 1000)):
        rates = [(squares*Fraction(66899224, 10**10)+count*extra)*h/(332192847*86400)
                 for count in work]
        print("First, replay, total T4-days", *map(float, rates), float(sum(rates)))


if __name__ == "__main__":
    periods()
    toy(12)
    toy(16)
    production()
