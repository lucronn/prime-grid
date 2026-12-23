"""Exact moment bounds for the independent midpoint cube on all-half digits."""

from fractions import Fraction as F
from itertools import combinations, product
from math import comb, isqrt, prod

from gfn_discovery_plane_capacity import target_bits
from structure import progression_primes, strong_prime_check


N = 1 << 21
DRAW = 1 << 13
CAP = (1 << 31) - 1


def pairings(slots):
    """Number of perfect matchings of an even number of labeled slots."""
    return prod(range(slots - 1, 0, -2))


def triple_count(n):
    return (n - 1)*(n - 2)//6


def moments(n, last):
    """Enclose E[X^(2m)] using connected components of pairings."""
    total = triple_count(n)
    component = [0, 1]
    for r in range(2, last + 1):
        component.append(F(pairings(6*r)*n**(r+1), 6**(2*r)*total**r))

    upper = [F(1)]
    lower = [F(1)]
    for m in range(1, last + 1):
        upper.append(sum(comb(2*m-1, 2*r-1)*component[r]*upper[m-r]
                         for r in range(1, m+1)))
        doubled = pairings(2*m)
        distinct = F(prod(range(total-m+1, total+1)), total**m)
        remainder = upper[m] - doubled
        lower.append(max(F(0), doubled*distinct - remainder))
    return lower, upper


def small_rings():
    """Compare the sign formula and the moment enclosures to ordered cubes."""
    checked = aliases = 0
    for n in (4, 8):
        triples = [[] for _ in range(n)]
        for i, j, k in combinations(range(n), 3):
            wraps, row = divmod(i+j+k, n)
            triples[row].append((i, j, k, (-1)**wraps))
        total = triple_count(n)
        assert all(len(row) == total for row in triples)
        sums = [[0]*7 for _ in range(n)]
        for signs in product((-1, 1), repeat=n):
            cube = [0]*n
            cyclic = [0]*n
            for i, j, k in product(range(n), repeat=3):
                wraps, row = divmod(i+j+k, n)
                term = signs[i]*signs[j]*signs[k]
                cube[row] += (-1)**wraps*term
                cyclic[row] += term
            for row in range(n):
                value = sum(s*signs[i]*signs[j]*signs[k] for i, j, k, s in triples[row])
                diagonal = row*pow(3, -1, n) % n
                correction = -2*(-1)**(3*diagonal//n)*signs[diagonal]
                assert cube[row] == 6*value + correction and cube[row] != 6*value
                aliases += cyclic[row] != cube[row]
                for m in range(1, 7):
                    sums[row][m] += value**(2*m)
                checked += 1
        lower, upper = moments(n, 6)
        for row in sums:
            for m in range(1, 7):
                exact = F(row[m], (1 << n)*total**m)
                assert lower[m] <= exact <= upper[m]
    assert aliases
    print("Small cube coordinates, changes under positive wrap", checked, aliases)


def radix_floor():
    """Floor each binary root so the result is <= 2^(target_bits/N)."""
    exponent = target_bits()
    assert exponent == 332_192_806
    scale = root = 1 << 192
    for _ in range(21):
        root = isqrt(root*scale*(1 + exponent % 2))
        exponent //= 2
    radix = (root << exponent)//scale
    assert radix > 2**158
    # Independent midpoint bins never touch the switching boundary here.
    assert F(1, radix-1) + F(1, 1 << 15) < F(1, 2*DRAW)
    return radix


def check_tail(radix, modulus, threshold, m, lower, upper):
    # All quantities except printed decimal summaries are exact rationals.
    error = N**2*((F(1, 2) + F(1, radix))**3 - F(1, 8))
    assert error < F(1, 1 << 100)
    assert 5*(radix+1)*2**310 < radix**3
    # Cover the raw cube, a centered 10+6 split and a projection error 1/1024.
    needed = (F(3, 2) + F(1, 1024))*F(modulus, radix**3) + 1 + F(1, 4) + error
    variance = F(9, 16)*triple_count(N)
    assert needed**2 < threshold**2*variance
    margin = lower[m+1] - threshold**2*upper[m]
    assert margin > 0
    probability = margin**2 / upper[2*m+2]
    print("Threshold, moment index, squared threshold needed, moment margin, probability floor",
          threshold, m, float(needed**2/variance), float(margin), float(probability))
    return probability


def physical():
    radix = radix_floor()
    step = N//4
    fields = progression_primes(step, CAP)
    assert fields == [q for q in range(1 + step, CAP+1, step) if strong_prime_check(q)]
    top = fields[-16:]
    print("Radix lower bound, largest 16 octet multipliers", radix, [q//step for q in top])
    lower, upper = moments(N, 20)
    assert lower[10] > 653_375_799 and upper[9] < 34_516_395
    assert upper[20] < 3227*10**20
    for m in (5, 6, 9, 10, 12, 20):
        print("Moment and bounds", 2*m, float(lower[m]), float(upper[m]))
    ideal = check_tail(radix, 2**496, F(426, 100), 9, lower, upper)
    octets = check_tail(radix, prod(top), F(301, 100), 5, lower, upper)
    assert ideal > F(225, 10**11) and octets > F(104, 10**7)
    assert min(ideal, octets) > F(2, 10**11)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    small_rings()
    physical()
