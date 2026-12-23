"""Cyclic products, a twisted quadratic count and its one-dimensional evaluation."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import comb, gcd
from random import Random

import numpy as np

from bank_prefix import supply
from binary_rank import timed
from character import jacobi
from cubic_sign_price import PAIR_ERROR, PROOF
from cycle_bit import SQUARE_SECONDS
from dyadic import N_BITS
from eta import BOUND
from inert_cube import POPULATION, inert_pool
from primitive import divisors
from probe import YEAR
from signed_price import FULL_BYTES, geometric
from signed_root import factors, run_controls
from structure import primes_through
from ternary_count import jordan, quotient


ROUNDS = 76


def products():
    checks = Counter()
    for n in range(5, 96, 2):
        if n % 3 == 0:
            continue
        # Rows are t coefficients. Columns are already reduced modulo X^n-1.
        ring = np.zeros((n+1, n), dtype=np.int64)
        ring[0, 0] = 1
        for j in range(n):
            ring[1:j+2] -= np.roll(ring[:j+1], j, axis=1)
            ring[1:j+2] %= 3
        weights = [((n*n-1)//12-r*(n-r)//2) % 3 for r in range(n)]
        trace = ring @ weights % 3
        by_order = [0]*(n+1)
        for d in divisors(n)[1:]:
            for k in range(n//d+1):
                by_order[d*k] += (-1)**k*comb(n//d, k)*(jordan(d)//3)
        assert all(v % 3 == w for v, w in zip(by_order, trace))
        assert all(gcd(n, j) > 1 or trace[j] == 0 for j in range(1, n))
        reduced = np.zeros(n, dtype=np.int64)
        reduced[0] = 1
        for j in range(1, n):
            reduced = (reduced-np.roll(reduced, j)) % 3
        scalar = n*(jordan(n)//3) % 3
        assert sum(j*v for j, v in enumerate(trace)) % 3 == -scalar % 3
        assert reduced @ weights % 3 == scalar
        assert int(reduced @ [r*(r-n) for r in range(n)])*2 % 3 == scalar
        checks["moduli"] += 1
        checks["coefficients"] += n+1
        if n > 13:
            continue
        jet = np.zeros((n+1, n, n), dtype=np.int64)
        jet[0, 0, 0] = 1
        for x, y in product(range(n), repeat=2):
            shifted = np.roll(jet, (x, y), axis=(1, 2))
            jet -= shifted
            jet[1:] += shifted[:-1]
            jet %= 9
        assert not np.any(jet[:n])
        assert jet[n, 0, 0] == pow(n, n-2, 9)*jordan(n) % 9
        checks["torus jets"] += 1
    print("products", dict(checks))


def local(parts, a):
    return sum(quotient(p)*sum(jacobi(a, p)**j for j in range(1, e+1))
               for p, e in parts) % 3


def prepare(n):
    assert n % 3 == 2
    residues = np.arange(n, dtype=np.int64)
    squares = residues*residues % n
    multiplicities = np.bincount(squares, minlength=n)
    prefix = np.zeros((3, n+1), dtype=np.int64)
    for i in range(3):
        prefix[i, 1:] = np.cumsum(multiplicities*(residues % 3 == i))
    # Fold the equal contributions of y and -y.
    return prefix, squares[:(n+1)//2]


def ordered(n, a, table):
    prefix, squares = table
    shifts = (3*a % n)*squares % n
    cuts = n-shifts
    before, after = (1-shifts) % 3, -shifts % 3
    values = prefix[before, cuts]+prefix[after, n]-prefix[after, cuts]
    return (quotient(n)+2*int(values.sum())-int(values[0])) % 3


def check_twists():
    checks = Counter()
    for n in (*range(5, 162, 2), 275, 455, 1445):
        if n % 9 not in (2, 5):
            continue
        table = prepare(n)
        parts = factors(n)
        xs = np.arange(n)**2 % n
        passed = units = 0
        for a in range(1, n):
            if gcd(a, n) != 1:
                continue
            units += 1
            answer = ordered(n, a, table)
            assert answer == local(parts, a)
            if n <= 161 or a <= 12:
                count = np.count_nonzero(((xs[:, None]+3*a*xs) % n) % 3 == 1)
                assert answer == (quotient(n)+count) % 3
                checks["pair tables"] += 1
            passed += answer == quotient(n)*jacobi(a, n) % 3
        if parts == [(n, 1)]:
            assert passed == units
            checks["primes"] += 1
        elif all(e == 1 for _, e in parts):
            assert 4*passed <= 3*units
            checks["squarefree composites"] += 1
        if n >= 275:
            print("nontrivial examples", n, parts, passed, units)
        if n == 1445:
            assert passed == units
        checks["units"] += units
    print("twists", dict(checks))


def sign_laws():
    # Count ordered sign vectors by the number of negative signs in each class.
    cases = 0
    maximum = Q(0)
    for length in range(2, 17):
        for positive in range(length+1):
            for negative in range(length-positive+1):
                target = positive-negative
                if target % 3 == 0:
                    continue
                neutral = length-positive-negative
                passing = 0
                for x, y, z in product(range(positive+1), range(negative+1), range(neutral+1)):
                    s = target-2*(x-y)
                    if (s-target*(-1)**(x+y+z)) % 3 == 0:
                        passing += comb(positive, x)*comb(negative, y)*comb(neutral, z)
                maximum = max(maximum, Q(passing, 2**length))
                assert 4*passing <= 3*2**length
                cases += 1
    assert maximum == Q(3, 4)
    print("sign classes, max survival", cases, maximum)


def controls():
    times = Counter()
    with timed(times, "pool"):
        cases = inert_pool()
    with timed(times, "extra"):
        trial = primes_through(997)
    with timed(times, "draws"):
        rng = Random(20261217)
        words = [rng.getrandbits(164) for _ in range(ROUNDS)]
    run_controls(cases, "uniform", lambda n, counts: True, times["pool"])
    run_controls(cases, "TF997", lambda n, counts: all(n == p or n % p for p in trial),
                 times["pool"]+times["extra"])
    for diagnostic in (False, True):
        def keep(n, counts):
            table = factors(n) if diagnostic else prepare(n)
            for i, raw in enumerate(words):
                a = raw % n or 1
                counts["draws"] += 1
                if gcd(a, n) != 1:
                    counts["gcd"] += 1
                    return False
                answer = local(table, a) if diagnostic else ordered(n, a, table)
                if answer != quotient(n)*jacobi(a, n) % 3:
                    counts[f"failure {i+1}"] += 1
                    return False
            return True

        run_controls(cases, "factored" if diagnostic else "ordered", keep,
                     times["pool"]+times["draws"])


def budget():
    size = POPULATION
    delta = ROUNDS*PAIR_ERROR
    rate = Q(3, 4)+Q(1, BOUND**2)
    mean, second = geometric(rate, ROUNDS)
    cap = Q(404, 100)
    variance = size*(second-1+ROUNDS**2*delta)+3*size**2*ROUNDS**2*delta
    slack = size*(cap-mean-ROUNDS*delta)-ROUNDS
    overrun = variance/(variance+slack**2)
    failures = size*(rate**ROUNDS+delta)
    repeated = size*8*(Q(1, BOUND**2)+Q(1, 30*BOUND))
    lower = supply(size)-overrun-failures-repeated
    assert slack > 0 and lower > Q(1, 2)
    print("mean, overrun, false, repeated, conditional floor", *map(float, (
        mean, overrun, failures, repeated, lower)))
    print("shared word bits, total bytes", 2*(N_BITS+28)+128, ROUNDS*FULL_BYTES)
    for ratio in (1, 2, 3):
        room = (YEAR-76)*86400-2*ratio*PROOF-size*Q(1, 1000)
        seconds = room/(size*cap)
        print("relative price, draw seconds, slots", ratio, float(seconds),
              int(seconds/(ratio*SQUARE_SECONDS)))


if __name__ == "__main__":
    products()
    check_twists()
    sign_laws()
    controls()
    budget()
