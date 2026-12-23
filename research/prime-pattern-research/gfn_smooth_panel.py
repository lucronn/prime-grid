"""Best possible local scores with every smooth character on the doubled GFN grid."""

from decimal import Decimal as D, localcontext
from fractions import Fraction
from itertools import product
from math import comb, gcd

import numpy as np

from structure import primes_through


K = 1 << 55
POPULATION = 6413294
ORDER = 1346
SCALE = 1 << 54
SUBDIVISIONS = 128
STOP = 55*SUBDIVISIONS
WHEEL = 105
SMALL = (2, 3, 5, 7)
LIMIT = 1 << 20
YEAR = 31557600


def ceil_div(n, d):
    return -(-n//d)


def length(p):
    return (p**SUBDIVISIONS-1).bit_length()


def upper_tails(primes, stop=STOP):
    """Upward fixed-point harmonic tails, including every positive power of p."""
    f = np.zeros(stop+1, dtype=np.int64)
    f[0] = SCALE
    for p in primes:
        step = length(p)
        f[0] += ceil_div(int(f[0]), p-1)
        f[1:step+1] += ceil_div(int(f[0]), p)
        for start in range(step+1, stop+1, step):
            size = min(step, stop+1-start)
            prior = f[start-step:start-step+size]
            f[start:start+size] += (prior+p-1)//p
    assert f[0] < 1 << 61 and np.all(f[:-1] >= f[1:]) and f[-1] >= 0
    return f.tolist()


def smooth_terms(primes, stop, value=1, level=0):
    if not primes:
        yield value, level
        return
    p = primes[0]
    step = length(p)
    while level < stop:
        yield from smooth_terms(primes[1:], stop, value, level)
        value *= p
        level += step


def small_part():
    # For each possible unit residue of the remaining factors, exclude q divisible by 3,5,7.
    classes = [r for r in range(WHEEL) if gcd(r, WHEEL) == 1]
    allowed = np.array([[gcd((r*a << 24)+1, WHEEL) == 1 for a in range(WHEEL)]
                        for r in classes], dtype=np.int64)
    hist = np.zeros((WHEEL, STOP+1), dtype=np.int64)
    count = 0
    for value, level in smooth_terms(SMALL, STOP):
        hist[value % WHEEL, level] += ceil_div(SCALE, value)
        count += 1
    assert count < 1_000_000 and int(hist.sum()) < 5*SCALE
    hist[:, ::-1].cumsum(axis=1, out=hist[:, ::-1])
    tail = upper_tails(SMALL)[-1]
    restricted = (allowed @ hist).max(axis=0)+tail
    assert np.all(restricted[:-1] >= restricted[1:])
    print("Small products, classes, zero and end ceilings", count, len(classes),
          int(restricted[0]), int(restricted[-1]))
    return restricted.tolist()


def combine(small, large, bits):
    """Abel sum of the maximum permissible small part against upper large-part tails."""
    end = bits*SUBDIVISIONS
    total = small[end]*large[0]
    total += sum((small[end-j]-small[end-j+1])*large[j] for j in range(1, end+1))
    return Fraction(total, SCALE**2)


def controls(small):
    tests = cells = 0
    for k, y, (i, j) in product((6, 8, 10, 15, 18, 24, 35, 48, 60, 72),
                                 (2, 3, 5, 7), ((1, 1), (2, 3), (5, 6))):
        b = k
        for p in primes_through(y):
            while b % p == 0:
                b //= p
        a = k//b
        hits = np.zeros((a, a), dtype=np.int32)
        for u, v in product(range(k), repeat=2):
            if (i*u+j*v-5) % k == 0:
                hits[u % a, v % a] += 1
        assert np.count_nonzero(hits) == a and np.all((hits == 0) | (hits == b))
        safe = Fraction(k, k-1)
        match = safe*(1-Fraction(1, b))
        variance = Fraction(a-1, (k-1)**2)
        assert (match+(a-1)*safe)/a == 1
        assert (match**2+(a-1)*safe**2)/a == 1+variance
        for m in (2, 4, 8):
            moment = (match**m+(a-1)*safe**m)/a
            assert moment <= min(safe**(m-1), 1+comb(m, 2)*safe**(m-2)*variance)
        tests += 1
        cells += a*a
    bad = sum((3*u+3*v) % 6 == 0 for u, v in product(range(0, 6, 2), repeat=2))
    assert bad == 9
    # Exact finite prefixes at two coprime residual classes check both the sign and the cutoff.
    tail = upper_tails((11, 13), 10*SUBDIVISIONS)
    terms = [a for a, _ in smooth_terms(SMALL+(11, 13), 14*SUBDIVISIONS)]
    for h in range(11):
        bound = combine(small, tail, h)
        for b in (1, 17, 19, 23):
            actual = sum(Fraction(1, a) for a in terms
                         if a >= 1 << h and gcd((a*b << 24)+1, WHEEL) == 1)
            assert actual <= bound
    print("Local laws, cells, nonprimitive count, finite tails", tests, cells, bad, 44)


def exponent(primes, small, y):
    large = upper_tails([p for p in primes if 7 < p <= y])
    masses = [combine(small, large, bits) for bits in range(56)]
    # A nonunit rough cofactor below 2^20 has to be prime for both cutoffs.
    assert y*y > LIMIT and LIMIT == 1 << 20
    by_band = [0]*20
    for p in primes:
        if p > y:
            by_band[p.bit_length()-1] += ceil_div(SCALE, p*p)
    rough = sum(masses[54-j]*amount/SCALE for j, amount in enumerate(by_band))
    for j in range(20, 54):
        rough += masses[54-j]*(Fraction(1, (1 << j)-1)-Fraction(1, (2 << j)-1))
    rough += masses[0]/((1 << 54)-1)
    c = Fraction(K, K-1)
    # exp(x) <= 1/(1-x) for 0 <= x < 1.
    a = ORDER*c/(2*(1-Fraction(ORDER-2, K-1)))
    assert a < y
    result = c*(masses[-1]+a*rough)
    scaled = ceil_div(result.numerator*10**16, result.denominator)
    upper = D(scaled)/10**16
    print("Y, large-part end, smooth, rough, X ceiling", y, large[-1],
          float(masses[-1]), float(a*rough), upper)
    return upper


def score_bound(n, exponent_bound):
    return ((D(POPULATION)/n).ln()/ORDER+D(ORDER-1)*exponent_bound/ORDER).exp()


def threshold(chance):
    low, high = 1, POPULATION
    assert chance(low) < D(".5") < chance(high)
    while high-low > 1:
        n = (low+high)//2
        if chance(n) < D(".5"):
            low = n
        else:
            high = n
    assert chance(low) < D(".5")-D("1e-30") and chance(high) > D(".5")+D("1e-30")
    return high, round(chance(low), 14), round(chance(high), 14)


def projected_limits(x, width):
    p = D("1.781072417990198")*79/width
    c = D(K)/(K-1)
    discrepancy = comb(POPULATION, 2)*169*p*p*c*c*(D(168)/(K-2)).exp()/(K-1)
    assert discrepancy < D("2e-14")
    # Price deliberately omits setup, screening, verification and retries.
    optimistic = D(332192650)*D(".00588782191")
    assert int(YEAR/optimistic) == 16

    def marginal(n):
        return n*p*score_bound(n, x)

    def joint(n):
        r = p*score_bound(n, x)
        return 1-(-n*r).exp()+n*r*r/2+D("2e-14")

    print("Width, 16-slot gross ceiling, replacement error", width,
          round(marginal(16), 14), float(discrepancy))
    for label, law in (("marginal", marginal), ("joint", joint)):
        n, below, at = threshold(law)
        print(label, "threshold, adjacent ceilings, mixed years, F years, needed seconds/job",
              n, below, at, round(n*optimistic/YEAR, 6), round(D(n)*2012699/YEAR, 6),
              round(D(YEAR)/n, 7))


def run():
    small = small_part()
    controls(small)
    primes = primes_through(LIMIT)
    for y in (4096, 68299):
        x = exponent(primes, small, y)
        for n in (12, 15, 16, 1660855):
            print("Slots, excess", n, round(score_bound(n, x)-1, 12))
        if y == 4096:
            print("Half percent gate", score_bound(1660855, x) < D("1.005"))
        else:
            print("Three-modulus gate", x < D(".064658"))
            for width in (333192839, 332192807):
                projected_limits(x, width)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    with localcontext() as context:
        context.prec = 60
        run()
