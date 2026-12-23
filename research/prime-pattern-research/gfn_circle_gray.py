"""Matched, high-shift fourth powers plus one with prescribed circle parity bits."""

from itertools import product
from math import gcd, prod

from flint import fmpz


# Tuples are (odd real, even imaginary, positive exponent). Index is the
# requested four-bit mask on depths 3 through 6. Empty mask is the prime.
PATTERNS = (
    (),
    ((5, 4, 1),),
    ((3, 8, 1),),
    ((5, 4, 2),),
    ((1, 16, 1),),
    ((11, 4, 2), (5, -4, 4)),
    ((3, 8, 2),),
    ((5, 4, 2), (9, -4, 1)),
    ((3, 32, 1),),
    ((9, 4, 2), (5, -4, 4)),
    ((5, 8, 2), (3, -8, 4)),
    ((5, 4, 2), (7, -12, 1)),
    ((1, 16, 2),),
    ((5, 4, 1), (1, 16, 2)),
    ((3, 8, 2), (7, -8, 1)),
    ((5, 4, 2), (7, 8, 2)),
)


def multiply(z, w):
    a, b = z
    c, d = w
    return a*c-b*d, a*d+b*c


def valuation(x):
    assert x
    return (x & -x).bit_length()-1


def progression(pattern, shift):
    """Combine the selected roots and the class 1 modulo six."""
    residue, period = 1, 6
    for a, c, exponent in pattern:
        q = a*a+c*c
        assert q % 8 == 1 and fmpz(q).is_prime() and gcd(period, q) == 1
        r = int(fmpz(a*pow(c, -1, q) % q).sqrtmod(q))
        r = min(r, q-r)
        power = q
        for _ in range(1, exponent):
            correction = -((r**4+1)//power)*pow(4*r**3, -1, q) % q
            r += power*correction
            power *= q
        assert (r**4+1) % power == 0 and (a-c*r*r) % q == 0
        d = r*pow(2**shift, -1, power) % power
        residue += period*((d-residue)*pow(period, -1, power) % power)
        period *= power
    return residue, period


def first_example(pattern):
    start = 1 << 53
    end = start+(1 << 50)
    residue, period = progression(pattern, 81)
    seed = period//6
    for index, d in enumerate(range(start+(residue-start) % period, end, period)):
        n = (d << 81)**4+1
        cofactor, rem = divmod(n, seed)
        assert not rem
        if n % 17 and gcd(cofactor, seed) == 1 and not fmpz(d).is_perfect_power():
            if fmpz(cofactor).is_probable_prime() and fmpz(cofactor).is_prime():
                return d, index
    raise AssertionError("no certified cofactor in the fixed progression")


def verify(d, shift, bits, pattern):
    """Generate one representative for each orientation with the cofactor fixed."""
    x = (d << shift)**2
    n = x*x+1
    assert n.bit_length() == bits and n < 1 << (6*valuation(x)-2)
    assert d < 1 << shift and gcd(d, 6) == 1 and not fmpz(d).is_perfect_power()
    assert all(n % k for k in range(2, 33))
    seed = 1
    for a, c, exponent in pattern:
        q = a*a+c*c
        assert fmpz(q).is_prime() and gcd(seed, q) == 1
        assert (a-c*x) % q == 0
        seed *= q**exponent
    cofactor, rem = divmod(n, seed)
    assert not rem and gcd(cofactor, seed) == 1 and fmpz(cofactor).is_prime()
    seen = set()
    mask = 0
    for indices in product(*(range(e+1) for _, _, e in pattern)):
        z = (x, 1)
        for (a, c, _), j in zip(pattern, indices, strict=True):
            step = multiply((a, -c), (a, -c))
            q = a*a+c*c
            for _ in range(j):
                real, imag = multiply(z, step)
                assert real % q == imag % q == 0
                z = real//q, imag//q
        u, v = map(abs, z)
        assert u*u+v*v == n and u % 2 == 0 and v % 2 == 1
        assert 0 < u <= x and v > 0 and u not in seen
        seen.add(u)
        if u != x:
            assert 3 <= valuation(u) <= 6
            mask ^= 1 << (valuation(u)-3)
    assert x in seen and len(seen) == prod(e+1 for _, _, e in pattern)
    return mask, len(seen)-1


def main():
    running = 0
    for n in range(1, 257):
        running ^= 1 << valuation(n)
        assert running == n ^ (n >> 1)
    for d, pattern, target in ((2453, ((13, 12, 1),), 1),
                               (2587, ((5, -8, 1),), 2),
                               (2863, ((9, -4, 2),), 3),
                               (2455, (), 0)):
        assert verify(d, 12, 94, pattern)[0] == target
    rows = points = 0
    for target, pattern in enumerate(PATTERNS):
        d, index = first_example(pattern)
        assert d % 6 == 1 and 2**53 <= d < 2**53+2**50
        mask, interior = verify(d, 81, 537, pattern)
        assert mask == target
        rows += index+1
        points += interior
        print("mask, D, offset, interior", mask, d, index, interior)
    print("Total positions visited and interior points", rows, points)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable exact checks")
    main()
