"""Stress test the proposed selection rule with arbitrary bucket responses."""
from fractions import Fraction
from itertools import product
from math import ceil, comb, exp, expm1, fsum, log2, sqrt
from statistics import median
from time import process_time

import gmpy2 as g
import numpy as np
from flint import arb, ctx, fmpz

from grid_census import YEAR, checked_ms
from grid_heritage_binary import H, P
from grid_heritage_classhold import FIRST_ELIGIBLE
from grid_heritage_quintic import F, frobenius, proth

# Outward bounds from grid_heritage_classmass.md, after sieving through 2^22.
# Columns give the uniform cofactor ratio R and the square charge per label.
BOUNDS = {
    1: ("37.719", "3.83244e-9"),
    2: ("4.9530", "1.90886e-9"),
    4: ("1.40301", "9.52766e-10"),
    8: ("0.54368", "4.77355e-10"),
    16: ("0.24141", "2.40278e-10"),
}
PRESENT = Fraction("0.63385")
MEAN = Fraction("1.005")
POSITIONS = (H-1-FIRST_ELIGIBLE)//2+1
SURVIVORS = 10_141_564


def clean_cases(buckets, z, occupied):
    """Place z composites in exactly this many buckets avoiding the prime."""
    onto = sum((-1)**(occupied-j)*comb(occupied, j)*j**z for j in range(occupied+1))
    return comb(buckets-1, occupied)*onto


def one_prime(buckets, attempts):
    """Exact probability of success against a composite-first responder."""
    ways = [1] + [0]*(buckets-1)
    z = 0
    while True:
        assert sum(ways) == (buckets-1)**z
        assert all(w == clean_cases(buckets, z, k) for k, w in enumerate(ways))
        wins = sum(w*Fraction(min(attempts, k+1), k+1) for k, w in enumerate(ways))
        yield wins / buckets**z
        ways = [0] + [k*ways[k]+(buckets-k)*ways[k-1] for k in range(1, buckets)]
        z += 1


def loss_bound(buckets, attempts):
    assert 1 <= attempts <= buckets
    worst, at = Fraction(0), 0
    for z, chance in enumerate(one_prime(buckets, attempts)):
        if z and (1-chance)/z > worst:
            worst, at = (1-chance)/z, z
        if worst >= Fraction(1, z+1):
            return worst, at


def exhaustive(buckets, attempts, primes, composites):
    """Average the exact sampling outcome over every assignment of labels."""
    chance = Fraction(0)
    for colors in product(range(buckets), repeat=primes+composites):
        occupied = len(set(colors))
        bad = len(set(colors[primes:]))
        drawn = min(attempts, occupied)
        chance += 1-Fraction(comb(bad, drawn), comb(occupied, drawn))
    return chance / buckets**(primes+composites)


def verify():
    cases = 0
    for buckets in range(1, 6):
        for attempts in range(1, buckets+1):
            reference = one_prime(buckets, attempts)
            for composites in range(5):
                lower = next(reference)
                assert exhaustive(buckets, attempts, 1, composites) == lower
                assert exhaustive(buckets, attempts, 2, composites) >= lower
                cases += 2
    print("Exhaustive cases", cases)
    assert loss_bound(12, 5) == (Fraction(1, 12), 1)


def report():
    proof = ceil((H-1+5)*checked_ms()["checked_ms"]/1000)
    assert proof == 3_120_251 and 10*proof < YEAR-1000 < 11*proof
    print("Projected seconds for one long proof", proof)
    print("f, buckets, tries, worst z, penalty, composite mean bound, "
          "conditional success floor, maximum c, available seconds, seconds/label")
    for level, buckets, attempts in [(4, 16, 4), (4, 17, 4), (4, 12, 5), (4, 16, 5),
                                     (8, 5, 3), (16, 2, 2)]:
        ratio, square = map(Fraction, BOUNDS[level])
        penalty, at = loss_bound(buckets, attempts)
        repeats = POSITIONS*square
        limit = MEAN*ratio + repeats
        floor = PRESENT-penalty*limit
        max_c = ((PRESENT-Fraction(1, 2))/penalty-repeats)/(MEAN*ratio)
        left = YEAR-1000-(attempts+1)*proof
        print(level, buckets, attempts, at, penalty, *map(float, (limit, floor, max_c)),
              left, left/SURVIVORS)
        if buckets == 12:
            slack = floor - Fraction(1, 2)
            print("Extra false mean, missed prime probability budget separately",
                  float(slack/penalty), float(slack))
            print("Mean seconds per subset", left/buckets)
            scaled = -expm1(-0.95 * 1.0047421247105093)
            print("Illustrative floor at 95% exposure and mean",
                  scaled - float(penalty*(Fraction("0.95")*MEAN*ratio+repeats)))
    for level in (1, 2):
        ratio, square = map(Fraction, BOUNDS[level])
        print("Uniform among distinct, 9 tries, budget from same linear bound",
              level, max(0, float(PRESENT-(MEAN*ratio+POSITIONS*square)/34)))


def roots(n):
    """Find one witness to each condition directly, given only the integer."""
    assert 2 < n < 1 << 30
    block = 1 << 15
    quintic = eighth = None
    for start in range(0, n, block):
        x = np.arange(start, min(start+block, n), dtype=np.int64)
        if quintic is None:
            value = x-1
            for coefficient in reversed(F[:-2]):
                value = (value*x+coefficient) % n
            indices = np.flatnonzero(value == 0)
            if indices.size:
                quintic = start + int(indices[0])
                assert sum(c*quintic**j for j, c in enumerate(F)) % n == 0
        if eighth is None:
            square = x*x % n
            indices = np.flatnonzero(square*square % n == n-1)
            if indices.size:
                eighth = start + int(indices[0])
                assert pow(eighth, 4, n) == n-1
        if quintic is not None and eighth is not None:
            break
    return quintic, eighth


def reduced():
    # Last input deliberately adds a composite with joint witnesses.
    tests = [1+P*u*u for u in range(4, 65, 4) if u % 3] + [1+P*1360**2]
    start = process_time()
    answers = {n: roots(n) for n in tests}
    elapsed = process_time()-start
    admitted = {n: pair for n, pair in answers.items() if None not in pair}
    primes = [n for n in tests if fmpz(n).is_prime()]
    assert primes == [398_273, 520_193]
    assert list(admitted) == primes + [234_899_201]
    assert 10_313*22_777 == 234_899_201
    print("Small inputs, witnesses, scan CPU seconds", len(tests), admitted, elapsed)
    # Either prime on its own against the composite, then both together.
    assert exhaustive(12, 5, 1, 1) == Fraction(11, 12)
    assert exhaustive(12, 5, 2, 1) == Fraction(143, 144)


def density_check():
    """Run the actual coefficient and sieve depth at reduced exponents."""
    wheel = g.primorial(1 << 22)
    scale = 22*exp(float(arb.const_euler()))
    probabilities = []
    hits = []
    comparison = []
    for j in range(1100, 4097, 2):
        n = 1 + (P << j)
        if g.gcd(wheel, n) != 1:
            continue
        probabilities.append(scale/(j+log2(P)))
        prime = proth(n)
        if prime:
            assert pow(3, P << (j-1), n) == n-1
            hits.append(j)
        if prime or len(probabilities) % 40 == 1:
            comparison.append((n, prime))
    assert len(probabilities) == 239 and hits == [1420, 2764]
    # Exact lower tail under the independent model, keeping only counts 0..2.
    tail = [1.0, 0.0, 0.0]
    for p in probabilities:
        for k in (2, 1):
            tail[k] = (1-p)*tail[k] + p*tail[k-1]
        tail[0] *= 1-p
    print("Survivors, observed prime exponents, modeled mean, SD, P(at most two)",
          len(probabilities), hits, fsum(probabilities),
          sqrt(fsum(p*(1-p) for p in probabilities)), fsum(tail))
    elapsed = {proth: [], frobenius: []}
    for run in range(3):
        for method in list(elapsed)[::(-1)**run]:
            start = process_time()
            actual = [method(n) for n, _ in comparison]
            elapsed[method].append(process_time()-start)
            assert actual == [prime for _, prime in comparison]
    print("Comparison exponents", [n.bit_length()-7 for n, _ in comparison])
    print("Median CPU seconds", {m.__name__: median(v) for m, v in elapsed.items()})


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.threads = 1
    verify()
    report()
    reduced()
    density_check()
