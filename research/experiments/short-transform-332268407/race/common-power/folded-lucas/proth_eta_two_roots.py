"""Exact constants for the first two prime roots beyond the 34-bit sieve."""

from fractions import Fraction
from math import isqrt
from re import finditer

from proth_eta_band34 import COUNT, EXPONENT, LIVE, UPPER, mask34


def prime(n):
    return n > 1 and all(n % j for j in range(2, isqrt(n)+1))


def geometry():
    assert (EXPONENT, COUNT, UPPER) == (332_192_807, 2**26, 2**34)
    p, q = 17_179_869_209, 17_179_869_263
    assert [n for n in range(UPPER+1, q+1) if prime(n)] == [p, q]
    D = p*q
    B = COUNT//2
    R = ((-2-pow(2, -EXPONENT, D))*pow(3, -1, D)-B) % D
    assert R == 14_580_828_427_939_697_065
    roots = [(R+B) % z for z in (p, q)]
    assert roots == [12_676_490_262, 1_205_569_378]
    for z, t in zip((p, q), roots, strict=True):
        assert t >= COUNT and (1+(2+3*t)*pow(2, EXPONENT, z)) % z == 0

    r, s = -60_162_069_092_703, 1_257_121
    u, v = 56_806_538_327_602, 3_718_875
    assert (r-R*s) % D == (u-R*v) % D == 0
    assert r*v-u*s == -D and 0 < s < v
    A, C = Fraction(abs(r)+abs(u), B), abs(s)+abs(v)
    bound = 9_600_000
    assert bound > A and (bound-A)**2 > A**2+C**2
    assert bound**4 < 2**93
    assert p**64 < 2**2177 and D > 2**68 and B//2 == 2**24
    print("First primes, uncentered roots, centered CRT root", p, q, roots, R)
    print("Determinant, scaled coordinate bounds", -D, A, C)


def all_degrees():
    # The sup norm is < 2*p^k. For k >= 2, positivity at k=2 and
    # a positive slope prove the strict inequality for every larger k.
    height = Fraction(2177, 64)
    stretch = Fraction(93, 4)
    slope = 68 - height*(1+stretch/24)
    assert slope > 0 and 2*slope > 1+stretch/24
    assert height+1 < 2*24 and height+1+stretch < 68
    print("Logarithmic margin at k=2 and its increase", 2*slope-1-stretch/24, slope)


def discrete():
    mask = mask34()
    assert LIVE == 4_798_678 and len(mask)*8 == COUNT
    gap = max(m.end()-m.start() for m in finditer(rb"\x00+", mask))
    assert gap == 22
    distance = 8*(gap+2)
    B = COUNT//2
    assert distance == 192 and 2*295**2*distance <= B
    assert 2*4096**2 <= B
    print("Longest run of empty bytes, distance bound", gap, distance)


if __name__ == "__main__":
    geometry()
    all_degrees()
    discrete()
