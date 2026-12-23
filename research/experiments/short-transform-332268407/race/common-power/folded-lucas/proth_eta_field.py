"""Finite checks of the binary theta identities and their conjugate sections."""

from collections import defaultdict
from functools import lru_cache
from math import isqrt, prod

from flint import fmpz


LIMIT = 1 << 17
RADIUS = isqrt(LIMIT-1)


def multiply(left, right):
    result = set()
    for a in left:
        for b in right:
            if a+b < LIMIT:
                result.symmetric_difference_update((a+b,))
    return result


def scale(values, k):
    return {k*i for i in values if k*i < LIMIT}


@lru_cache(maxsize=None)
def theta(s, a):
    modulus = 1 << s
    result = set()
    for x in range(-RADIUS+(RADIUS+a) % modulus, RADIUS+1, modulus):
        result.symmetric_difference_update((x*x,))
    return result


def identities():
    t = theta(2, 1)
    t3, t9 = scale(t, 3), scale(t, 9)
    u = t ^ t9
    v = {x*x for x in range(2, RADIUS+1, 2) if x % 3}
    w = {x*x for x in range(1, RADIUS+1) if x % 3}
    assert multiply(t, t3) == scale(t ^ t3, 4)
    assert multiply(t3, t9) == scale(t3 ^ t9, 4)
    assert multiply(scale(u, 2), u) == t3
    assert v ^ scale(v, 4) == scale(u, 4)
    assert multiply(scale(u, 2), v ^ {0}) == scale(t ^ t3, 2)
    assert w ^ scale(w, 4) == u
    assert multiply(u, scale(w, 8) ^ {0}) == t
    assert multiply(u, scale(w, 8)) == t9
    assert multiply(u, scale(w, 16)) == {
        n for n in multiply(u, v) if n % 8 == 1
    }
    checks = 0
    for s in range(3, 13):
        half = 1 << (s-1)
        y, previous = theta(s, 1), theta(s-1, 1)
        rhs = multiply(scale(t, 1 << (2*s-3)), scale(previous ^ theta(s-2, 1), 2))
        assert scale(y, 2) ^ multiply(previous, y) == rhs
        assert pow(5, 1 << (s-3), 2*half) == 1+half
        for a in range(1, min(half, RADIUS+1), 2):
            left = multiply(theta(s, a), y)
            i, j = (a+1)//2, (a-1)//2
            right = multiply(theta(s, i), theta(s, j))
            right ^= multiply(theta(s, i+half), theta(s, j+half))
            assert left == scale(right, 2)
            checks += 1
    print("Addition identities", checks, "degree cutoff", LIMIT)


def section(s):
    half = 1 << s
    modulus = 2*half
    odd, triples, even = (defaultdict(set) for _ in range(3))
    for x in range(1, RADIUS+1):
        square = x*x
        residue = square % modulus
        if x % 2:
            odd[residue].add(square)
            if x % 3 == 0:
                triples[residue].add(square)
        elif x % 3:
            even[residue].add(square)
    for b in odd:
        a = isqrt(min(odd[b]))
        assert odd[b] == theta(s, a)
        other = theta(s, a*pow(3, -1, half))
        assert triples.get(b, set()) == scale(other, 9)

    def conjugate(unit):
        support = set()
        for c in even:
            b = ((1-c)*unit*unit) % modulus
            support ^= multiply(odd[b] ^ triples[b], even[(c*unit*unit) % modulus])
        return support

    # Include empty even residue classes. A unit can rotate them into the prefix.
    for c in range(0, modulus, 4):
        even.setdefault(c, set())
    expected = defaultdict(set)
    for n in range(17, LIMIT, 24):
        if prod(e+1 for _, e in fmpz(n).factor()) % 4 == 2:
            expected[n % modulus].add(n)
    trace = set()
    unit = 1
    order = 1 << (s-2)
    residues = set()
    for _ in range(order):
        residue = unit*unit % modulus
        residues.add(residue)
        row = conjugate(unit)
        assert row == expected[residue]
        trace ^= row
        unit = unit*5 % modulus
    assert len(residues) == order and min(trace) == 17
    assert trace == set().union(*expected.values())
    print("s", s, "raw hits", len(expected[1]), "conjugates", order, "trace hits", len(trace))


def main():
    identities()
    for s in range(4, 11, 2):
        section(s)


if __name__ == "__main__":
    main()
