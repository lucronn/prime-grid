"""Signed lattice gcds, cyclic-quotient controls and the fixed two-base generator."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd, prod

from binary_rank import BASE, composite_witness, prime_certificate, timed
from orbit_norm import linear_ideal
from structure import primes_through


def odd_part(value):
    return value // (value & -value)


def mixed_basis(order, rotations):
    """A triangular basis modulo d, followed by two integral row additions."""
    d = order//2
    pivot = next(i for i, u in enumerate(rotations) if u % 2)
    inverse = pow(rotations[pivot], -1, d)
    rows = []
    for i, u in enumerate(rotations):
        row = [0]*len(rotations)
        row[i] = 1
        row[pivot] = d if i == pivot else d//2 - ((u*inverse + d//2) % d)
        rows.append(row)
    rows[0] = [x+y for x, y in zip(rows[0], rows[1])]
    rows[-1] = [x-2*y for x, y in zip(rows[-1], rows[0])]
    return rows


def relation_gcd(order, rotations, ratios, rows, reduce=True):
    common = 0
    for row in rows:
        phase, residue = divmod(sum(x*u for x, u in zip(row, rotations)), order//2)
        assert residue == 0
        top = bottom = 1
        for power, (a, b) in zip(row, ratios):
            if power < 0:
                a, b = b, a
            top *= a**abs(power)
            bottom *= b**abs(power)
        difference = top + bottom if phase % 2 else top - bottom
        if reduce:
            difference //= gcd(top, bottom)
        common = gcd(common, difference)
    assert common
    return odd_part(common)


def cyclic_index(order, rotations, ratios):
    """Reduce the first odd rotation, then impose each other generator directly."""
    pivot = next(i for i, u in enumerate(rotations) if u % 2)
    first = linear_ideal(order, ratios[pivot], 1, rotations[pivot])
    index = first.index
    for i, (u, (a, b)) in enumerate(zip(rotations, ratios)):
        if i != pivot:
            index = gcd(index, b*pow(first.root, u % order, index)-a)
    return index


def quotient_controls():
    counts = Counter()
    bases = ((2, 1), (3, 2), (-3, 1), (5, 3))
    for s, u, v in product((5, 6, 7, 9), (-7, -4, -1, 0, 1, 2, 3, 5, 14),
                           (-5, -2, 0, 3, 4)):
        order = 2**s
        rotations = u, 3, v
        rows = mixed_basis(order, rotations)
        for ratios in product(bases, repeat=3):
            index = relation_gcd(order, rotations, ratios, rows)
            assert index == cyclic_index(order, rotations, ratios)
            assert gcd(index, prod(a*b for a, b in ratios)) == 1
            counts["triples"] += 1
            counts["nontrivial"] += index > 1
    # An unreduced basis embeds the prime 3 even though the quotient is trivial.
    example = 32, (1, 1), ((3, 1), (6, 1)), ((17, -1), (-1, 1))
    assert relation_gcd(*example, reduce=False) == 3
    assert relation_gcd(*example) == cyclic_index(*example[:3]) == 1
    print("quotient controls", dict(counts))


def square_control(order, prime):
    base = prime_certificate(prime, 1)
    root = pow(base, (prime-1)//order, prime)
    modulus = prime**2
    lift = pow(root, prime, modulus)
    assert pow(lift, order//2, modulus) == modulus-1
    rotations = 0, -3, 4
    # The zero rotation pins the common index to a divisor of p².
    ratios = [(modulus+2, 2)]
    for u, b in zip(rotations[1:], (3, 5)):
        value = Fraction(b*pow(lift, u, modulus) % modulus, b)
        ratios.append(value.as_integer_ratio())
    rows = mixed_basis(order, rotations)
    assert relation_gcd(order, rotations, ratios, rows) == modulus
    assert cyclic_index(order, rotations, ratios) == modulus


def generate(s, counts):
    order = 2**s
    step = 2**(s//2)
    powers = [(a, a**step) for a in range(2, 34)]
    second = [(b, b**(order//(2*step))+1) for b in range(-512, 513) if b]
    counts["pairs"] += len(powers)*len(second)
    hits = {}
    for a, power in powers:
        for b, last in second:
            common = odd_part(gcd(power-b, last))
            if common == 1:
                continue
            counts["nontrivial"] += 1
            assert common % order == 1
            if order**2//2 <= common < order**2 and common % (2*order) == order+1:
                hits.setdefault(common, (a, b))
                counts["in range"] += 1
    return hits


def compare():
    counts = Counter()
    costs = Counter()
    for s in (5, 6, 7, 9, 10, 11, 12):
        order = 2**s
        with timed(costs, "generator"):
            hits = generate(s, counts)
            if hits:
                divisors = primes_through(order)
                for n, (a, _) in hits.items():
                    assert all(n % p for p in BASE if p <= 17)
                    assert pow(a, order//2, n) == n-1
                    assert all(n % p for p in divisors)
        with timed(costs, "TF17 baseline"):
            raw = [order*k+1 for k in range(order//2+1, order, 2)]
            pool = [n for n in raw if all(n % p for p in BASE if p <= 17)]
            divisors = primes_through(order)
            primes = {}
            for n in pool:
                if composite_witness(n) is None:
                    primes[n] = prime_certificate(n, 1)
                    assert all(n % p for p in divisors)
        assert hits.keys() <= primes.keys()
        assert set(primes) == {n for n in raw if all(n % p for p in divisors)}
        counts.update(raw=len(raw), survivors=len(pool), primes=len(primes), unique=len(hits))
        print("s, survivors, primes, outputs", s, len(pool), len(primes), hits)
        if s <= 10:
            for prime in primes:
                square_control(order, prime)
                counts["prime squares"] += 1
    print("generator", dict(counts))
    print("seconds through proof and trial replay", dict(costs))


if __name__ == "__main__":
    quotient_controls()
    compare()
