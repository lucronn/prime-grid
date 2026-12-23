"""Check fixed Euler prefixes and continuation support on the 26 requested diagonals."""

from fractions import Fraction
from functools import cache
from math import comb
from time import process_time


def bounds():
    """Use rational constants so no prize-scale integer needs to be allocated."""
    exponent = 166_096_401
    slopes = [(u, ell) for u in (5, 21, 29) for ell in range(1, u//2+1)]
    assert len(slopes) == 26
    assert min(Fraction(u, 2)-ell for u, ell in slopes) == Fraction(1, 2)
    assert max(ell for _, ell in slopes) == 14
    # For intervals of length at least T/64 ending before 2T.
    # This is a conservative relative error for T >= 2^100.
    density = Fraction(75, 196)
    assert exponent >= 200
    assert density - Fraction(192, 1 << 50) > Fraction(3, 8)
    assert (Fraction(3, 8)*16)**2 > 14
    # The partial first coordinate is <191T/64. Bound the second minus first.
    assert Fraction(191, 64*3) == Fraction(191, 192)
    assert max(Fraction(7, 4)*Fraction(9, 32), Fraction(95, 64*3)) == Fraction(95, 192)
    base = 1 << 16
    assert (Fraction(1, 192) - Fraction(14, base-1))*(1 << 100) > 2*base+10
    assert Fraction(1 << 100, 192) - 11 > 4*(base-1)
    for strips, minimum in ((48, Fraction(1, 4)), (31, Fraction(9, 32))):
        area = sum(Fraction(63-i, 64**2) for i in range(1, strips+1))
        scale = area*Fraction(3, 8)**2
        assert scale > Fraction(1, 20)
        assert scale*minimum**2 > Fraction(1, 256)
        print("Common strips, lower bound in units of T squared", strips, scale)

    area = sum(Fraction(1, 4)*(3-Fraction(i, 4)-Fraction(1, 8)) for i in range(1, 10))
    assert 3*Fraction(71, 24) == 9-Fraction(1, 8)
    assert area*Fraction(3, 8)**2 > Fraction(1, 2)
    print("Special lower bound in units of Q squared", area*Fraction(3, 8)**2)
    print("Strict powers of two, common and special", 2*exponent-8, 2*exponent-1)


@cache
def mobius(n):
    answer = 1
    divisor = 2
    while divisor*divisor <= n:
        if n % divisor == 0:
            n //= divisor
            if n % divisor == 0:
                return 0
            answer = -answer
        divisor += 1
    return -answer if n > 1 else answer


@cache
def raw(n):
    """Unreduced recurrence for b_n."""
    if n == 0:
        return 1
    return sum(comb(2*n, i)*4**i*raw((n-i)//2) for i in range(n % 2, n+1, 2))


def unit(v):
    # Two doublings give at least twelve correct bits for every positive v.
    return raw(4*v) >> (3*v.bit_count())


def euler_indices(v, bound):
    """Canonical binary Euler indices for one actual slope."""
    modulus = 1 << 12
    assert bound < modulus
    coefficient = (unit(1)*unit(v) << (3*(v.bit_count()-1))) % modulus
    for d in range(1, bound+1, 2):
        exponent = coefficient*mobius(d)*pow(d, -1, modulus) % modulus
        while exponent:
            index = d*(exponent & -exponent)
            if index > bound:
                break
            yield index
            exponent &= exponent-1


def prefix_and_completion(r, s, cut):
    """Full XOR on large factors, then OR for available small odd-squarefree choices."""
    stride = 2*r+1
    allowed = ((1 << (r+1))-1)*sum(1 << (stride*j) for j in range(s+1))
    prefix = 1
    for v in range(1, s//(cut+1)+1):
        for index in euler_indices(v, min(r, s//v)):
            if index > cut:
                shift = index*(stride*v+1)
                prefix = (prefix ^ (prefix << shift)) & allowed

    completion = 1
    v = 1
    while v <= s:
        for index in range(1, min(cut, s//v)+1, 2):
            if mobius(index):
                shift = index*(stride*v+1)
                completion = (completion | (completion << shift)) & allowed
        v *= 2
    return prefix, completion, stride


def check_prefix(gap, u, ell, cut):
    q = 1 << gap
    r, s = ell*q-3, u*q//2-ell
    prefix, completion, stride = prefix_and_completion(r, s, cut)
    candidates = [n for n in range(cut+1, 2*cut) if n % 2 and mobius(n)]
    seen = set()
    live = 0
    for n in candidates:
        for m in candidates:
            a = n+m
            if a >= 3*cut or a > r:
                continue
            power = 2
            while n+power*m <= s:
                b = n+power*m
                address = a+stride*b
                assert address not in seen and (prefix >> address) & 1
                seen.add(address)
                live += (completion >> (r-a+stride*(s-b))) & 1
                power *= 2
    print("Gap, u, ell, cut, distinct odd states, reachable", gap, u, ell, cut, len(seen), live)
    return len(seen), live


def check_coverage():
    mask = 1
    total = 0
    checks = 0
    for index in range(1, 1024, 2):
        if not mobius(index):
            continue
        if index > 11:
            assert index <= total-5
        mask |= mask << index
        total += index
        if index >= 11:
            assert mask == ((1 << (total+1))-1) ^ (1 << 2) ^ (1 << (total-2))
            checks += 1
    print("Squarefree subset intervals checked", checks)


if __name__ == "__main__":
    start = process_time()
    bounds()
    check_coverage()
    cases = ((5, 5, 2, 8), (6, 5, 2, 17), (7, 5, 2, 40),
             (6, 29, 1, 20), (4, 29, 9, 48), (5, 29, 9, 95), (5, 29, 9, 96))
    results = [check_prefix(*case) for case in cases]
    print("Total odd states and reachable states", [sum(column) for column in zip(*results)])
    print("CPU seconds", round(process_time()-start, 5))
