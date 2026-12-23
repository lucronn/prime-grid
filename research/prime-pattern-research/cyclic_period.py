"""Exact finite-ring cyclic resultants and a product-bias audit for cyclic_trace.md."""

from collections import Counter
from fractions import Fraction as Q
from math import lcm, prod

import numpy as np

from binomial_bounds import UPPER
from character import jacobi
from dyadic import N_BITS
from eta import BOUND
from inert_cube import POPULATION
from primitive import divisors
from quadratic_check import ramanujan
from signed_root import factors
from ternary_count import jordan


LIFTS = (
    [2, 0, 0, 1, 1],
    [1, 0, 0, 0, 2, 1],
    [2, 0, 0, 0, 0, 1, 1],
    [1, 0, 0, 0, 0, 1, 2, 1],
)


def companion(poly):
    d = len(poly)-1
    matrix = np.eye(d, k=-1, dtype=np.int64)
    matrix[:, -1] = -np.array(poly[:-1])
    return matrix % 9


def unit_det(matrix):
    """Exact Gaussian elimination with unit pivots over Z/9."""
    work = matrix.tolist()
    value = 1
    for i, row in enumerate(work):
        if row[i] % 3 == 0:
            j = next(j for j in range(i+1, len(work)) if work[j][i] % 3)
            work[i], work[j] = work[j], work[i]
            row = work[i]
            value = -value
        value = value*row[i] % 9
        inv = pow(row[i], -1, 9)
        for j in range(i+1, len(work)):
            scale = work[j][i]*inv % 9
            for k in range(i+1, len(work)):
                work[j][k] = (work[j][k]-scale*row[k]) % 9
    return value


def odd_products(poly, limit, start=1, stride=2):
    # For monic P and odd n the product is det(I-C^n).
    matrix = companion(poly)
    identity = np.eye(len(matrix), dtype=np.int64)
    step = np.linalg.matrix_power(matrix, stride) % 9
    power = np.linalg.matrix_power(matrix, start) % 9
    values = {}
    for n in range(start, limit+1, stride):
        values[n] = unit_det(identity-power)
        power = power @ step % 9
    return values


def fingerprints():
    for poly in LIFTS:
        j = len(poly)-1
        period = 3**j-1
        # Each odd residue occurs once among 5, 11, ... through 3*period.
        base = odd_products(poly, 3*period, 5, 6)
        assert len({n % period for n in base}) == period//2
        signatures = {n: [] for n in base}
        for h in range(j):
            changed = poly.copy()
            changed[h] += 3
            for n, value in odd_products(changed, 3*period, 5, 6).items():
                ratio = value*pow(base[n], -1, 9) % 9
                assert ratio % 3 == 1
                signatures[n].append((ratio-1)//3)
        active = [tuple(v) for v in signatures.values()]
        assert len(set(active)) == len(active) == period//2
        print("degree, represented odd residues, distinct", j, len(active), len(set(active)))
    odd = 1
    for j in range(1, 8):
        m = 3**j-1
        odd = lcm(odd, m//(m & -m))
        if j == 6:
            cells = 2*prod((p-1)*p**(e-1) for p, e in factors(odd))
            assert cells == 63360
            print("degree six period, cells, representative union", odd, cells, float(cells*UPPER))
    assert 9*odd > BOUND
    print("degree seven odd period and combined step", odd, 9*odd)


def primitive_products():
    # P=(1+X)^4+3, with a separate leading factor 4.
    poly = [4, 4, 6, 4, 1]
    values = odd_products(poly, 257)
    polynomials = {1: [-1, 1]}
    counts = Counter()
    for n in values:
        if n % 3 == 0:
            continue
        values[n] = values[n]*pow(4, n, 9) % 9
        assert values[n] == 16*(n*n-3) % 9
        if n == 1:
            continue
        mobius = prod(pow(values[d], ramanujan(n//d, 1), 9) for d in divisors(n)) % 9
        # Independent multiplication of the cyclotomic factor in Z/9[X]/P.
        # Divide X^n-1 by all proper cyclotomic polynomials over the integers.
        phi = [0]*(n+1)
        phi[0], phi[n] = -1, 1
        for d in divisors(n)[:-1]:
            factor = polynomials[d]
            result = [0]*(len(phi)-len(factor)+1)
            for k in reversed(range(len(result))):
                lead = phi[k+len(factor)-1]
                result[k] = lead
                for h, coeff in enumerate(factor):
                    phi[k+h] -= coeff*lead
            assert not any(phi)
            phi = result
        polynomials[n] = phi
        matrix = companion(poly)
        identity = np.eye(4, dtype=np.int64)
        value = np.zeros_like(matrix)
        for coeff in reversed(phi):
            value = (value @ matrix+coeff*identity) % 9
        direct = unit_det(value)*pow(4, len(phi)-1, 9) % 9
        assert direct == mobius == (1+jordan(n)) % 9
        counts["primitive products"] += 1
    print(dict(counts))


def query_bound():
    degree = 1024
    mass = sum(Q(2, j) for j in range(28, 50))/POPULATION
    mass += Q(N_BITS+28, 28*(2**50-1))
    assert 2*degree*mass < Q(487, 10**6)
    assert (4*degree)**14 <= BOUND**6
    print("mean reciprocal bound, zero risk, Fourier bits", float(mass),
          float(2*degree*mass), N_BITS//14-degree)
    for p, q in ((101, 107), (197, 499)):
        sets = []
        for prime in (p, q):
            cells = Counter()
            for a in range(1, prime):
                args = (a+1, a-1, a+2)
                if any(v % prime == 0 for v in args):
                    continue
                cells[jacobi(a, prime), tuple(jacobi(v, prime) for v in args)] += 1
            sets.append(cells)
        transcripts = Counter()
        for (u, first), c in sets[0].items():
            for (v, second), d in sets[1].items():
                key = tuple(x*y for x, y in zip(first, second))
                transcripts[u, v, key] += c*d
        assert len(transcripts) == 32
        assert sum(transcripts.values()) == (p-4)*(q-4)
        print("global transcript cells", p*q, len(transcripts), min(transcripts.values()))


if __name__ == "__main__":
    fingerprints()
    primitive_products()
    query_bound()
