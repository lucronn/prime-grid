"""Sparse verification of a one-bit trace rank obstruction, without building the matrix."""

from math import gcd, isqrt
from flint import fmpz

BITS = 91_800
BASES = {
    332_268_407: 2_169_224_207,
    337_223_773: 2_266_074_719,
    404_001_473: 2_200_996_079,
    1_000_000_007: 2_200_996_079,
}


def supported(p, d, x):
    """Is d a divisor of some term in the progression?"""
    return gcd(d, 2*p) == 1 and d*pow(d, -1, 2*p) <= x


def other_candidates(p, x, h):
    """Enumerate r = 1 + 2mh, r ≡ 7 mod 8, with r*l inside the progression."""
    cap = (x - 1)//(2*h)
    split = isqrt(cap)
    step = 2*(h % p)
    target = 3*h % 4
    assert step and p % 2 and fmpz(p).is_prime()
    found = set()
    for m in range(1, split + 1):
        if m % 4 != target:
            continue
        residue = (1 + step*m) % (2*p)
        if residue % p:
            multiplier = pow(residue, -1, 2*p)
            if multiplier <= cap//m and (1 + 2*h*m)*multiplier <= x:
                found.add(m)
    inv_step = pow(step, -1, p)
    for multiplier in range(1, split + 1, 2):
        if multiplier % p == 0:
            continue
        residue = ((pow(multiplier, -1, p) - 1)*inv_step) % p
        first = split + 1 + (residue - split - 1) % p
        for m in range(first, cap//multiplier + 1, p):
            if m % 4 == target and (1 + 2*h*m)*multiplier <= x:
                found.add(m)
    return sorted(found)


def largest_power(p, x, r):
    a, upper = 0, x.bit_length()
    while upper - a > 1:
        mid = (upper + a)//2
        if r**mid <= x:
            a = mid
        else:
            upper = mid
    d = r**a
    while not supported(p, d, x):
        a -= 1
        d //= r
    return a, d


def small_checks():
    cases = 0
    for p in (11, 13, 17, 19, 23, 29):
        for k in range(8, 19):
            x = 1 << k
            a, d = largest_power(p, x, 7)
            h = 3*d//7
            expect = {m for m in range(1, (x - 1)//(2*h) + 1)
                      if (m*h) % 4 == 3 and supported(p, 1 + 2*h*m, x)}
            assert a and other_candidates(p, x, h) == sorted(expect)
            cases += 1
    return cases


def certificate(p, x, r):
    order = (r-1)//2
    assert r % 8 == 7 and fmpz(r).is_prime() and fmpz(order).is_prime()
    assert pow(2, order, r) == 1 and pow(2, order, r*r) != 1
    a, d = largest_power(p, x, r)
    h = order*(d//r)
    assert a >= 2 and (2*(d//r) + 1)**2 > x
    assert d > x//(2*p*r)
    candidates = other_candidates(p, x, h)
    witnesses = {}
    assert order > 1_000_000_007
    for m in candidates:
        q = 1 + 2*m*h
        assert q % 8 == 7 and supported(p, q, x)
        divisor = next((t for t in range(3, 50_000, 2)
                        if (1 + 2*m*order*pow(r, a-1, t)) % t == 0), None)
        assert divisor and 1 < divisor < q and q % divisor == 0
        witnesses[m] = divisor
    rank = (r-1)*(order-1)*(d//(r*r))
    assert rank.bit_length() == 91_772
    return dict(p=p, r=r, a=a, rank_bits=rank.bit_length(),
                cap=(x - 1)//(2*h), witnesses=witnesses)


if __name__ == "__main__":
    print("small checks", small_checks())
    for exponent, base in BASES.items():
        print(certificate(exponent, 1 << BITS, base))
