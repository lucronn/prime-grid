"""Verify the comparison with two independent squares and the exact orbit cap."""

from collections import defaultdict
from fractions import Fraction
import json
from math import gcd
import sys

from flint import fmpz

from adjacent_mirror import HERE, distance, sine


def involution(a, b):
    n = a*b
    h = (2*b*pow(b, -1, a)-1) % n
    assert h*h % n == 1 and h not in (1, n-1)
    return h


def uniform_pair(a, b):
    """All pairs of roots, including zero and nonunits, with strict order score."""
    n = a*b
    h = involution(a, b)
    stats = defaultdict(lambda: [0, 0])
    matches = ties = 0
    half = pow(2, -1, n)
    for x in range(n):
        for y in range(n):
            first, second = distance(x, n), distance(y, n)
            t, u = (x+y)*half % n, (x-y)*half % n
            truth = sine(t, n)*sine(u, n)
            assert truth == (first > second)-(first < second)
            if not truth:
                ties += 1
                continue
            matches += truth == sine(t*h % n, n)*sine(u*h % n, n)
            stats[x*x % n, y*y % n][int(truth > 0)] += 1
    correlation = sum(sine(t, n)*sine(t*h % n, n) for t in range(n))
    assert abs(correlation) <= a+b
    assert ties == 2*n-1
    active = n*n-ties
    assert 2*matches-active == correlation**2
    best = ties+sum(max(counts) for counts in stats.values())
    upper = Fraction(3*n*n+ties+correlation**2, 4)
    assert best <= upper
    return dict(a=a, b=b, pairs=n*n, ties=ties, correlation_sum=correlation,
                best=best, cap=str(upper))


def adjacent_orbits(a, b):
    """Compute the orbit cap without building a table of modular roots."""
    assert fmpz(a).is_prime() and fmpz(b).is_prime()
    n = a*b
    h = involution(a, b)
    votes = defaultdict(lambda: [0, 0])
    total = matches = 0
    for t in range(n):
        if gcd(t, n) != 1:
            continue
        u = pow(4*t, -1, n)
        current = sine(t, n)*sine(u, n)
        other = sine(h*t % n, n)*sine(h*u % n, n)
        votes[(t+u)**2 % n][int(current > 0)] += 1
        matches += current == other
        total += 1
    best = sum(max(counts) for counts in votes.values())
    assert 2*best == total+matches
    return dict(n=n, units=total, best=best, matched_opposites=matches)


def prime_check(n):
    """Reconstruct the target comparison from the given two square labels."""
    assert fmpz(n).is_prime() and n % 4 == 3
    distances = []
    for x in range(n):
        root = pow(x*x % n, (n+1)//4, n)
        distances.append(distance(root, n))
    assert distances == [distance(x, n) for x in range(n)]
    checked = 0
    for x in range(n):
        for y in range(n):
            target = sine((x+y)*pow(2, -1, n) % n, n)*sine((x-y)*pow(2, -1, n) % n, n)
            assert target == (distances[x] > distances[y])-(distances[x] < distances[y])
            checked += 1
    return checked


def run():
    control = json.loads((HERE/"adjacent_mirror.json").read_bytes())["result"]["examples"]
    recorded = {row["n"]:row["best"] for row in control if not row["prime"]}
    factors = [(131,173), (179,293), (233,263), (337,367)]
    rows = [adjacent_orbits(a, b) for a, b in factors]
    assert {row["n"]:row["best"] for row in rows} == recorded
    small = [(a,b) for a in range(3,14,2) for b in range(a+2,24,2) if gcd(a,b)==1]
    pairs = [uniform_pair(a,b) for a,b in small]
    checked = sum(prime_check(n) for n in (7, 31, 127, 191, 223))
    return dict(prime_pairs=checked, composites=pairs, adjacent=rows,
                composite_pairs=sum(r["pairs"] for r in pairs))


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("enable assertions, --record for the initial calculation")
    result = run()
    path = HERE/"free_mirror.json"
    if sys.argv[1:]:
        with path.open("x") as stream:
            json.dump(result, stream, indent=2)
            stream.write("\n")
    assert json.loads(path.read_bytes()) == result
    print(result["prime_pairs"], result["composite_pairs"], len(result["composites"]))
    print(result["adjacent"])
