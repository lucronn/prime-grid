"""Replay the complete character-sum and signed-rotation census tests at small exponents."""

from itertools import combinations
from math import gcd, prod

from flint import ctx, fmpz

from grid_census_detect import locate
from principal_mersenne_runs import factors, representatives


def quintic_crt(parts):
    """Small control with supplied prime factors, including repeated factors."""
    return prod(q**(e-1) * (q-1-gcd(4, q-1)) for q, e in parts)


def rotation_crt(p, parts):
    """Count exclusions independently at each prime power."""
    total = 1
    for q, e in parts:
        excluded = gcd(4*p, q-1)
        if p % 4 == 3 and pow(3, 4*p, q) != 1:
            excluded += 4*p
        total *= q**(e-1) * (q-1-excluded)
    return total


def signed_count(p):
    """No prime factors supplied. Visit every signed binary rotation class."""
    assert fmpz(p).is_prime() and p >= 5
    n = (1 << p)-1
    a = pow(3, 2*p, n)
    b = pow(a, -1, n)
    good = visited = 0
    for x in representatives(p):
        visited += 1
        y = pow(x, 2*p, n)
        test = x*(y*y-1)
        if p % 4 == 3:
            test *= (y-a)*(y-b)
        good += gcd(test, n) == 1
    assert 2*p*visited == n-1 and good % 2 == 0
    return good*2*p


def census(labels, sums):
    """Combine the complete sums before recovering the two hit counts."""
    x = -sum(sums[p] for p in labels if p % 4 == 1)//4 % 2
    y = -sum(sums[p] for p in labels if p % 4 == 3)//4 % 4
    return 11**x * 7**y % 20


def replay():
    ctx.threads = 1
    sums = {}
    hits = {}
    print("p, quintic, rotation, prime, signed classes visited")
    for p in range(5, 32, 2):
        n = (1 << p)-1
        prime = int(fmpz(n).is_prime())
        parts = factors(n)
        s = quintic_crt(parts)
        if p <= 19:
            assert s == sum(gcd(x**5-x, n) == 1 for x in range(n))
        if p <= 15:
            assert s == sum(fmpz(x**5-x).jacobi(n)**2 for x in range(n))
        assert s % 16 == (-4*prime) % 16
        if not fmpz(p).is_prime():
            continue
        sums[p] = s
        hits[p] = prime
        rotation = rotation_crt(p, parts)
        if p <= 23:
            assert signed_count(p) == rotation
        multiplier = (-1-p*(p % 4))//2
        assert rotation % (4*p) == 0
        assert multiplier*(rotation//4) % 4 == prime
        print(p, s, rotation, prime, (n-1)//(2*p) if p <= 23 else "CRT only")

    residues = set()
    checked = found = 0
    ordered = sorted(sums, key=lambda p: p % 4)
    for size in range(len(ordered)+1):
        for labels in combinations(ordered, size):
            expected = prod((1 << p)-1 for p in labels if hits[p]) % 20
            assert census(labels, sums) == expected
            residues.add(expected)
            split = sum(p % 4 == 1 for p in labels)

            def query(i, j, modulus):
                return census(labels[i:j], sums) % modulus

            answer = locate(labels, split, query)
            if expected == 1:
                assert answer is None
            else:
                assert answer in labels and hits[answer]
                found += 1
            checked += 1
    assert len(residues) == 8
    print("subsets, residues, located", checked, sorted(residues), found)


if __name__ == "__main__":
    replay()
