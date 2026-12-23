"""Check exact signed and Jacobi root covers and projective alternatives."""

from collections import Counter
from itertools import product
from math import gcd, isqrt

from character import jacobi
from cubic_unit import local_bit
from overlap_check import factor
from primitive import divisors
from structure import primes_through


def covers():
    counts = Counter()
    primes = primes_through(isqrt(1023))
    for n in range(7, 1024, 24):
        parts = factor(n, primes)
        selected = {1} | {x for x in range(n) if jacobi(x*x+x+1, n) == 1}
        signed = range(1, n//3+1)
        sixths = {p: {pow(x, 6, p) for x in signed} for p, _ in parts}
        cubes = {p: {pow(x, 3, p) for x in selected} for p, _ in parts}
        for c in range(n):
            unit = gcd(c, n) == 1
            truth = local_bit(parts, c)
            assert truth == (unit and all(c*c % p not in sixths[p] for p, _ in parts))
            assert truth == all(c % p not in cubes[p] for p, _ in parts)
            counts["cases"] += 1
            counts["units"] += truth
            counts["nonunit c"] += not unit
        counts["moduli"] += 1
        counts["composites"] += parts != [(n, 1)]
        counts["Jacobi sites"] += len(selected)
        counts["signed pairs"] += len(signed)
    print("two exact covers", dict(counts))


def subgroups():
    counts = Counter()
    for p in primes_through(127):
        if p % 3 != 1:
            continue
        all_cubes = {x**3 % p for x in range(1, p)}
        for index in divisors(p-1):
            subgroup = {pow(x, index, p) for x in range(1, p)}
            covers_all = {x**3 % p for x in subgroup} == all_cubes
            assert covers_all == (index == 1 or (index == 3 and p % 9 != 1))
            counts["subgroups"] += 1
            counts["proper covers"] += covers_all and index > 1
        if p % 24 != 7:
            continue
        signs = [jacobi(x, p) for x in range(p)]
        for b, d in product(range(p), repeat=2):
            if signs[(b*b-4*d) % p] != -1:
                continue
            halves = {-1: set(), 1: set()}
            for x in range(1, p):
                halves[signs[(x*x+b*x+d) % p]].add(x**3 % p)
            for hit in halves.values():
                missed = len(all_cubes-hit)
                assert 24*(missed+1) >= p+1-10*p**0.5
                counts["halves"] += 1
                counts[f"covers p={p}"] += missed == 0
    print("subgroups and quadratic halves", dict(counts))


def projective():
    counts = Counter()
    for p in (7, 13):
        field = range(p)
        for c in range(1, p):
            actions = 0
            for a, b, d, e in product(field, repeat=4):
                if (a*e-b*d) % p == 0 or (a or b) != 1:
                    continue
                counts["PGL tests"] += 1
                # Reduce the clearing of denominators modulo X^3-c by evaluation
                # of the claimed polynomial identity at four different points.
                scale = (a**3-c*d**3) % p
                valid = all(((a*x+b)**3-c*(d*x+e)**3-scale*(x**3-c)) % p == 0
                            for x in range(4))
                diagonal = b == d == 0 and (a**3-e**3) % p == 0
                inverse = a == e == 0 and (b**3-c*c*d**3) % p == 0
                assert valid == (diagonal or inverse)
                if inverse:
                    root = c*d*pow(b, -1, p) % p
                    assert root**3 % p == c
                actions += valid
            assert actions == (6 if pow(c, (p-1)//3, p) == 1 else 3)
            counts["preserving"] += actions
    print("cubic ideal", dict(counts))


if __name__ == "__main__":
    covers()
    subgroups()
    projective()
