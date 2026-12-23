"""Exact hyperbola energies and small Weyl-operator checks for orbit_rank.md."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations_with_replacement, product

import numpy as np

from probe import HI, M
from structure import primes_through


def first_field(s):
    order = 2**s
    primes = primes_through(order)
    candidates = (order*k+1 for k in range(order//2+1, order, 2))
    p = next(n for n in candidates if all(n % q for q in primes))
    base = next(x for x in range(2, p) if pow(x, (p-1)//2, p) == p-1)
    generator = pow(base, (p-1)//order, p)
    subgroup = {pow(generator, j, p) for j in range(order)}
    assert p < order**2 and len(subgroup) == order
    return p, subgroup


def intersections(p, group, inverses):
    n = len(group)
    shifts = Counter((x-y) % p for x, y in product(group, repeat=2))
    energy = sum(v*v for v in shifts.values())
    assert shifts.pop(0) == n
    maximum = max(shifts.values())
    assert maximum**3 <= 64*n*n
    assert energy**3 <= 125*n**8
    tested = best = 0
    for a, b, c, d in product(range(-2, 3), repeat=4):
        if (a*d-b*c) % p == 0 or (b == c == 0) or (a == d == 0):
            continue
        count = 0
        for x in group:
            denominator = (c*x+d) % p
            if denominator and (a*x+b)*inverses[denominator] % p in group:
                count += 1
        best = max(best, count)
        tested += 1
    assert best**3 <= 64*n*n
    print("p, n, shift maximum, E2, maps, map maximum", p, n, maximum, energy, tested, best)


def triples(p, group, inverses):
    fibers = Counter()
    singular = 0
    for x, y, z in combinations_with_replacement(sorted(group), 3):
        s = (x+y+z) % p
        t = (inverses[x]+inverses[y]+inverses[z]) % p
        assert (s, t) != (0, 0)
        assert (s*t % p == 1) == ((x+y)*(y+z)*(z+x) % p == 0)
        assert (x*y+y*z+z*x-t*x*y*z) % p == 0
        if s*t % p != 1 and (x*x-y*y) % p == (y*y-z*z) % p == 0:
            assert x == y == z
            singular += 1
        different = len({x, y, z})
        fibers[s, t] += (1, 3, 6)[different-1]
    n = len(group)
    assert sum(fibers.values()) == n**3 and singular == n
    energy = sum(v*v for v in fibers.values())
    exceptional = sum(v for (s, t), v in fibers.items() if s*t % p == 1)
    largest = max(v for (s, t), v in fibers.items() if s*t % p != 1)
    assert exceptional <= 3*n*n and largest**3 <= 512*n*n
    assert energy**3 <= 20**3*n**11
    print("n, triple fibers, exceptional triples, max regular fiber, E3",
          n, len(fibers), exceptional, largest, energy)
    return energy


def last_pairs(p, group, inverses):
    # Four positive and two missing hyperbola points. Count the two orders
    # of the last pair using the roots of a quadratic, including a double root.
    square_count = Counter(x*x % p for x in range(p))
    total = 0
    pair_count = Counter(((a+b) % p, a*b % p) for a, b in product(group, repeat=2))
    for a, b, c, d in product(group, repeat=4):
        s = -(a+b+c+d) % p
        t = -(inverses[a]+inverses[b]+inverses[c]+inverses[d]) % p
        if not s or not t:
            total += len(group) if s == t == 0 else 0
            continue
        product_value = s*inverses[t] % p
        count = pair_count[s, product_value]
        if count:
            assert count == square_count[(s*s-4*product_value) % p]
        total += count
    return total


def spectrum(p, group, inverses, energy):
    x = np.arange(p)
    phases = np.exp(2j*np.pi*x/p)
    ceiling = p*energy/len(group)**6
    largest = 0.0
    for a, b in product((1, 2, 3), repeat=2):
        matrix = np.zeros((p, p), dtype=complex)
        for h in group:
            matrix[x, (x+a*inverses[h]) % p] += phases[b*h*x % p]
        matrix /= len(group)
        eigenvalues = np.linalg.eigvalsh(matrix.conj().T @ matrix)
        trace = float(sum(eigenvalues**3))
        assert eigenvalues[0] >= -1e-8 and eigenvalues[-1]**3 <= trace+1e-8
        assert trace <= ceiling+1e-8
        largest = max(largest, trace)
    print("p, largest sixth trace, exact energy ceiling", p, largest, ceiling)


def constants():
    assert M % 3 == 0 and M > 200
    # n=2^m, B=floor((2n)^(1/5)), A=floor(B^3/9). Use B>1000.
    assert M+1 > 5*10 and Q(1, 3)+Q(6, 1000) < Q(1, 2)
    # The Bezout order ceiling is <12 nB, with B<2^ceil((m+1)/5).
    assert 4+(M+5)//5 < M-1
    assert Q(131, 100)**5 < 4
    assert Q(13, 1024)+81/(Q(99, 100)**2*Q(131, 100)) < 64
    # The axis loss 5^(1/4)·2^(5·79/4)·n^(-1/12) fits as well.
    assert 1+Q(5*79, 4)-Q(M, 12) < 80-Q(M, 15)
    for bits, coefficient in ((4_429_200, 5), (7_382_000, 3)):
        assert coefficient*bits+166-2*Q(M, 15) < -20
    rows, lost, prefix = 3_100_000, 6_350_000, 2048
    assert 2*M-prefix-rows > lost
    assert Q(3*rows, 2)+lost+prefix+80-Q(M, 15) < -70_000
    assert 2*Q((lost//2-rows)**2, lost) > 2500*HI
    print("rank exponents for general / natural / approximate", 4_429_199, 7_381_999, rows)


if __name__ == "__main__":
    constants()
    for s in (3, 4, 5, 6, 9):
        p, group = first_field(s)
        inverses = [0]+[pow(x, -1, p) for x in range(1, p)]
        intersections(p, group, inverses)
        if s <= 6:
            energy = triples(p, group, inverses)
        if s <= 4:
            assert last_pairs(p, group, inverses) == energy
            spectrum(p, group, inverses, energy)
