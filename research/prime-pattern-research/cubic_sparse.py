"""Small direct lifts and exact height bounds for cubic roots and isomorphisms."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import gcd, prod

from dyadic import N_BITS
from eta import BOUND
from overlap_check import factor
from pell_roots import constraints, slopes
from structure import primes_through


PRIMES = primes_through(647)


def ordinary(c):
    return gcd(*(e for _, e in factor(c, PRIMES))) == 1


def cube_class(value):
    return {p: e % 3 for p, e in factor(value, PRIMES) if e % 3}


def lift(n, k, d, terms):
    """Use ordered triples, retaining each individual slot through folding."""
    size = len(terms)
    assert terms[0][0] == 0
    c = k << n
    slots = []
    original = []
    for indices in product(range(size), repeat=3):
        a = prod(terms[i][1] for i in indices)
        b = prod(terms[i][2] for i in indices)
        coefficient = a-d*b
        if not coefficient:
            continue
        exponent = sum(terms[i][0] for i in indices)
        wrap, position = divmod(exponent, n)
        row = tuple(indices.count(j) for j in range(1, size))+(-wrap,)
        slots.append((position, coefficient*k**(2-wrap), row))
        original.append((indices, coefficient << exponent))
    total = sum(value << pos for pos, value, _ in slots)
    quotient, rem = divmod(total, c-1)
    assert rem == 0
    if quotient:
        slots.extend([(0, quotient, (0,)*size), (n, -k*quotient, (0,)*(size-1)+(1,))])
    gap = max(1, sum(abs(v) for pos, v, _ in slots if pos < n).bit_length())
    solution = slopes(constraints(slots, gap), size)
    if not solution:
        assert n <= size*3**(size-1)*(gap-1)
        return False
    degree = solution[-1]
    powers = [0]+solution[:-1]
    reduced = Counter()
    for indices, value in original:
        q, j = divmod(sum(powers[i] for i in indices), degree)
        reduced[j] += value*Q(c)**(-q)
    assert not any(reduced.values())
    assert cube_class(d) in ({}, cube_class(c), cube_class(c*c))
    return True


def literal():
    counts = Counter()
    for n in (7, 9, 11, 13):
        for k in range(1, 65, 3):
            c = k << n
            if not ordinary(c):
                continue
            for j in range(1, n):
                for a, b, u, v in product(range(-2, 3), repeat=4):
                    if not (a or b) or not (u or v):
                        continue
                    numerator, denominator = a+(u << j), b+(v << j)
                    if denominator <= 0 or denominator % (c-1) == 0:
                        continue
                    for d in (2, 5, 7, k+1):
                        counts["trials"] += 1
                        if (numerator**3-d*denominator**3) % (c-1):
                            continue
                        counts["nonunit"] += gcd(denominator, c-1) > 1
                        ok = lift(n, k, d, [(0, a, b), (j, u, v)])
                        counts["lifted" if ok else "forced zero"] += 1
    print("literal sparse controls", dict(counts))


def planted():
    count = 0
    for n in (67, 127, 521, 4099):
        for k in (7, 13, 19):
            c = k << n
            assert ordinary(c)
            third, a = divmod(n, 3)
            for d, terms in ((k << a, [(0, 0, 1), (n-third, k, 0)]), (125, [(0, 5, 1)])):
                extra = [(j+5, u, v) for j, u, v in terms]
                for support in (terms, sorted(terms+extra)):
                    top = sum(u << j for j, u, _ in support)
                    bottom = sum(v << j for j, _, v in support)
                    assert bottom % (c-1) and (top**3-d*bottom**3) % (c-1) == 0
                    assert lift(n, k, d, support)
                    count += 1
    print("planted lifts", count)


def target():
    for t, bits in ((8, 21*2*192), (10, 576), (11, 29)):
        mass = BOUND*(BOUND+1)*t**3*2**(384+bits)
        gap = mass.bit_length()
        bound = t*3**(t-1)*(gap-1)
        assert bound < N_BITS
        print("cube t, bits, gap, n bound", t, bits, gap, bound)
    cubes = {a**3 for a in range(1, 647)}
    hits = {q-1 for q in cubes if 1 <= q-1 <= BOUND and q % 3 == 2}
    candidates = {k for k in cubes if k <= BOUND and k % 2 and k % 3 == 1}
    twice = {2*c for c in cubes}
    four_times = {4*c for c in cubes}
    exceptions = [k for k in candidates if k+1 not in cubes and
                  (k+1 in twice or k+1 in four_times)]
    assert exceptions == [1] and 647**3 > BOUND+1
    print("raw literal k+1 cubes, other odd-cube exceptions", len(hits), exceptions)
    # For an arbitrary 192-bit parameter use the conservative 415-bit C bound.
    height = 55_365_000
    assert 2*(3*height+10+3*415) < N_BITS-1
    print("two-embedding height", height)
    for bits, t in ((31+2*33, 10), (3*189, 10), (3*415, 9)):
        # P=A+BY+DY^2. The sum of reduced coefficient masses costs <= 25*38.
        mass = 25*38*t**3*2**(384+bits)*BOUND*(BOUND+1)
        gap = mass.bit_length()
        bound = t*3**(t-1)*(gap-1)
        print("map t, C-product bits, gap, n bound", t, bits, gap, bound)
        assert bound < N_BITS


if __name__ == "__main__":
    literal()
    planted()
    target()
