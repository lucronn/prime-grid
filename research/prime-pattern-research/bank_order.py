"""Proof caps and randomized survivor order with shared signed-square probes."""

from fractions import Fraction as Q
from functools import cache
from itertools import combinations, product
from math import comb, factorial

from binomial_bounds import RATE, UPPER
from cubic_lift import pool
from cubic_sign_price import PROOF, ROOM, two_primes
from cycle_bit import SQUARE_SECONDS
from dyadic import N_BITS, prove
from dyadic_check import replay
from eta import BOUND, SUPPLY
from quotient_packing import ATOM
from relation_bounds import log_interval
from signed_price import SHORT_ERROR
from signed_root import factors


CUT = 256
MAX_PRIMES = 6
ERROR = Q(1, 2**65)+(comb(32, 2)+32*BOUND)*ATOM


def tails():
    """Bonferroni lower bounds on P(X>=m) under the TF28 joint moments."""
    values = []
    for m in range(1, MAX_PRIMES+1):
        lower = 0
        for j in range(m, 21 if m % 2 else 20):
            coefficient = comb(j-1, m-1)*comb(SUPPLY, j)
            if (j-m) % 2:
                lower -= coefficient*UPPER**j
            else:
                loss = Q(j*j, 2*(BOUND-j)) if j > 1 else 0
                lower += coefficient*RATE**j*(1-loss)
        values.append(lower)
    assert values[1] == two_primes()
    assert all(x > y > 0 for x, y in zip(values, values[1:]))
    return values


def miss(f, m, k):
    return Q(comb(f, k), comb(f+m, k)) if f >= k else Q(0)


def verify_order(primes, composites, cap):
    items = tuple(primes)+tuple(composites)
    false = set(composites)
    checked = 0
    for k in range(1, min(cap, len(items))+1):
        misses = sum(false.issuperset(choice) for choice in combinations(items, k))
        assert Q(misses, comb(len(items), k)) == miss(len(false), len(primes), k)
        checked += comb(len(items), k)
    return checked


def controls():
    toy = 0
    for total in range(1, 10):
        for flags in product((0, 1), repeat=total):
            if any(flags):
                toy += verify_order([i for i, x in enumerate(flags) if x],
                                    [i for i, x in enumerate(flags) if not x], total)
    cases = pool()
    good = [n for n in cases if prove(*cases[n])]
    assert good == [n for n in cases if replay(*cases[n])]
    assert good == [n for n in cases if factors(n) == [(n, 1)]]
    bad = [n for n in cases if n not in good]
    checks = sum(verify_order(good, subset, 4)
                 for j in range(4) for subset in combinations(bad, j))
    print("subset checks toy, TF64, prime count", toy, checks, len(good))
    vector_count = 0
    for width in range(2, 8):
        vectors = list(range(1 << width))
        for signs in vectors[1:]:
            orthogonal = [v for v in vectors if (v & signs).bit_count() % 2 == 0]
            assert len(orthogonal) == 2**(width-1)
            for labels in vectors:
                fourier = sum((-1)**((labels & v).bit_count()) for v in orthogonal)
                assert fourier == len(orthogonal)*(labels in (0, signs))
                vector_count += 1
    print("local sign comparisons", vector_count)


def hull(points):
    """Upper concave hull of a sequence with increasing integer abscissae."""
    stack = []
    for x, y in points:
        while len(stack) >= 2:
            u, a = stack[-2]
            v, b = stack[-1]
            if (b-a)*(x-v) > (y-b)*(v-u):
                break
            stack.pop()
        stack.append((x, y))
    return stack


@cache
def square_lines(m, k):
    # Divide by F>0. A line at abscissa F-1 gives aF + bF(F-1).
    points = [(f-1, miss(f, m, k)/f) for f in range(1, CUT+1)]
    points.append((CUT, Q(1, CUT+1)))
    vertices = hull(points)
    lines = [(max(y for _, y in points), Q(0))]
    for (x, y), (u, v) in zip(vertices, vertices[1:]):
        slope = (v-y)/(u-x)
        if slope >= 0:
            lines.append((y-slope*x, slope))
    for a, b in lines:
        assert a >= 0 and b >= 0 and all(a+x*b >= y for x, y in points)
    if m == 1:
        assert lines[0][0] == Q(1, 4*k-2)
    return lines


def baseline(rounds, k, mass, quadratic=True):
    first = SUPPLY*(Q(1, 2)+SHORT_ERROR)**rounds
    second = SUPPLY*(SUPPLY-1)*(Q(1, 4)+SHORT_ERROR)**rounds
    chance = 0
    for m, weight in enumerate(mass, 1):
        lines = square_lines(m, k)
        if not quadratic:
            lines = lines[:1]
        loss = min(a*first+b*second for a, b in lines)
        chance += weight*max(0, 1-loss)
    return chance-ERROR


@cache
def edges(k, mass):
    # Terminal height 1 covers every larger F. Hull segments bound the loss
    # from assigning arbitrary conditional false-survivor counts to prime strata.
    segments = []
    for m, weight in enumerate(mass, 1):
        points = [(f, miss(f, m, k)) for f in range(CUT+1)]
        vertices = hull(points+[(CUT+1, Q(1))])
        for (x, y), (u, v) in zip(vertices, vertices[1:]):
            segments.append(((v-y)/(u-x), weight*(u-x)))
    return sorted(segments, reverse=True)


def sensitivity(mean, k, mass):
    chance = sum(mass)-ERROR
    for slope, capacity in edges(k, mass):
        used = min(mean, capacity)
        chance -= used*slope
        mean -= used
        if not mean:
            break
    return chance


def rough_counts():
    # log((n+28)/28-1) = log(n/28).
    exponent = (N_BITS//28).bit_length()-1
    upper = exponent*log_interval(Q(2))[1]+log_interval(Q(N_BITS, 28*2**exponent))[1]
    log_cap = Q(162891, 10000)
    assert upper < log_cap
    return [SUPPLY*UPPER*log_cap**j/factorial(j) for j in range(1, 6)]


def rough_mean(rounds, counts, scale):
    repeated = SUPPLY*8*(Q(1, BOUND**2)+Q(1, 30*BOUND))
    tail = (Q(1, 64)+SHORT_ERROR)**rounds
    mean = SUPPLY*tail
    for j, count in enumerate(counts, 1):
        contribution = scale*count+(repeated if j == 1 else 0)
        mean += contribution*((Q(1, 2**j)+SHORT_ERROR)**rounds-tail)
    return mean


def room(k):
    return ROOM-(k-1)*PROOF/SUPPLY


def prices():
    bounds = tails()
    mass = tuple(p-q for p, q in zip(bounds, bounds[1:]+[0]))
    print("supply tails", [float(p) for p in bounds])
    assert room(10) > 0 > room(11)
    for k in range(1, 11):
        values = []
        for quadratic in (False, True):
            for rounds in range(1, 33):
                lower = baseline(rounds, k, mass, quadratic)
                if lower > Q(1, 2):
                    values.append((rounds, float(lower)))
                    break
        assert len(values) == 2
        print("proof cap, linear, quadratic, seconds, slots, after 2 per root",
              k, *values, float(room(k)), int(room(k)/SQUARE_SECONDS),
              int(room(k)/SQUARE_SECONDS)-2*values[-1][0])
    counts = rough_counts()
    print("rough caps", [float(x) for x in counts])
    for scale in (1, 2, 10, 100):
        means = [rough_mean(t, counts, scale) for t in range(1, 33)]
        rows = []
        for k in range(1, 11):
            for t, mean in enumerate(means, 1):
                chance = sensitivity(mean, k, mass)
                if chance > Q(1, 2):
                    rows.append((t, k, float(chance), float(room(k)/t)))
                    break
        assert len(rows) == 10
        print("A, one proof, fewest, max s/root", scale, rows[0], min(rows),
              max(rows, key=lambda row: row[-1]))


if __name__ == "__main__":
    controls()
    prices()
