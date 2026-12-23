"""Primitive cyclotomic, radial and gamma readings of the log-prime signal."""

from math import gcd, log, prod
from statistics import median
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz, fmpz_poly

from proth_cm58wrapmoment import GROUPS, HIGH, M, multiplier, parts, proth, short_pools


def correction(x):
    y = arb(x) / 2
    return (y.tanh() / y).log()


def extrapolate(first, second):
    return (4*first - second) / 3


def mobius(factors):
    """Use supplied prime factors only in the independent checks."""
    terms = [(1, 1)]
    for p, _ in factors:
        terms += [(d*p, -sign) for d, sign in terms]
    return terms


def radial(terms, x):
    return sum(sign * (arb(x)/(2*d)).tanh().log() for d, sign in terms) - correction(x)


def check_small():
    eps = arb(2)**-130
    unit_tests = nonunit_tests = 0
    for n in range(3, 256, 2):
        units = [j for j in range(1, n) if gcd(j, n) == 1]
        poly = fmpz_poly.cyclotomic(n)
        value = arb(poly(1)).log()
        factors = parts(n)
        expected = arb(factors[0][0]).log() if len(factors) == 1 else arb(0)
        assert abs(value - expected) < eps
        normalizer = (2 * arb.pi()).log()
        all_values = [(arb(j) / n).lgamma() * 2 - normalizer for j in range(1, n)]
        assert abs(sum(all_values) + arb(n).log()) < eps
        assert abs(sum(all_values[j-1] for j in units) + value) < eps
        logs = {j: (2 * (arb(j)/n).sin_pi()).log() for j in range(1, n)}
        for a in range(2, min(n, 18)):
            g = gcd(a, n)
            numerator = sum(logs[(a*j) % n] for j in units)
            if g == 1:
                assert abs(numerator - value) < eps
                assert sorted(a*j % n for j in range(1, n)) == list(range(1, n))
                unit_tests += 1
            else:
                scale = len(units) // int(fmpz(n//g).euler_phi())
                assert abs(numerator - scale*arb(fmpz_poly.cyclotomic(n//g)(1)).log()) < eps
                assert (a*(n//g)) % n == 0
                nonunit_tests += 1
        terms = mobius(factors)
        samples = []
        for x in (1, 2):
            r = (-arb(x)/n).exp()
            direct = (poly(r)/poly(-r)).log() - correction(x)
            assert abs(direct - radial(terms, x)) < eps
            assert abs(poly(r)*poly(-r) - poly(r*r)) < eps
            defect = 1 - arb(len(units))/n
            alias = poly(-r).log() - ((1 + (-arb(x)).exp())/2).log()
            bound = sum(arb(x)**2 / (8*d*d) for d, _ in terms[1:])
            assert abs(alias - x*defect/2) < bound + eps
            samples.append(direct)
        assert abs(samples[0] - value) < sum(arb(1)/(12*d*d) for d, _ in terms[1:]) + eps
        assert abs(extrapolate(*samples) - value) < sum(arb(1)/(27*d**4) for d, _ in terms[1:]) + eps
    print("Odd moduli, unit and nonunit norm checks", 127, unit_tests, nonunit_tests)


def direct(n):
    """Fold conjugate primitive roots explicitly. No supplied factors or totient."""
    j = np.arange(1, (n+1)//2)
    theta = j[np.gcd(n, j) == 1] * (np.pi/n)
    sine, cosine = np.sin(theta)**2, np.cos(theta)**2
    samples = []
    for x in (1, 2):
        delta = np.sinh(x/(2*n))**2
        value = np.sum(np.log((sine+delta)/(cosine+delta)))
        samples.append(value - log(np.tanh(x/2)/(x/2)))
    return extrapolate(*samples)


def timed():
    _, pool = short_pools()[0]
    runs = []
    for _ in range(3):
        start = process_time()
        estimates = [direct(n) for n in pool]
        hits = [n for n, v in zip(pool, estimates) if v > log(n)/2]
        middle = process_time()
        truth = [n for n in pool if proth(n)]
        runs.append((middle-start, process_time()-middle))
        assert hits == truth == [n for n in pool if fmpz(n).is_prime()]
    errors = []
    for n, estimate in zip(pool, estimates):
        terms = mobius(parts(n))
        exact = extrapolate(radial(terms, 1), radial(terms, 2))
        errors.append(float(abs(exact - arb(estimate))))
    assert max(errors) < 1e-7
    print("Labels, primes, folded positions, maximum numerical error in nats",
          len(pool), len(truth), sum(n//2 for n in pool), max(errors))
    print("Median CPU ms direct roots and Proth", *(1000*median(t) for t in zip(*runs)))


def scaled():
    numbers = [1 + (multiplier(i) << 67) for group in GROUPS.values() for i in group]
    errors = [arb(0), arb(0)]
    for j, n in enumerate(numbers):
        factors = parts(n)
        assert min(p for p, _ in factors) > HIGH and gcd(prod(numbers[:j]), n) == 1
        assert proth(n) == bool(fmpz(n).is_prime())
        expected = arb(n).log() if proth(n) else arb(0)
        terms = mobius(factors)
        first, second = radial(terms, 1), radial(terms, 2)
        errors[0] += abs(first - expected)
        errors[1] += abs(extrapolate(first, second) - expected)
    assert errors[0] < arb(1)/(12*HIGH) and errors[1] < arb(1)/(81*HIGH**3)
    print("Scaled labels and sums of absolute analytic errors in bits",
          len(numbers), *(float(error/arb(2).log()) for error in errors))
    print("Pool bounds, one scale in decoder units and two scales in bits",
          2**36/(12*HIGH*log(2)), 1/(81*HIGH**3*log(2)))


def triprime():
    n = 1 + (multiplier(0) << 43)
    p, q, r = 1833749, 2775697, 473261293
    assert p*q*r == n and all(fmpz(t).is_prime() for t in (p, q, r))
    # Exponents of all nonconstant terms in numerator and denominator of the ratio.
    def expand(u, v, w):
        return {u: -1, v: -1, w: -1, u+v: 1, v+w: 1, w+u: 1, u+v+w: -1}

    numerator = expand(p, q, r)
    denominator = expand(p*q, p*r, q*r)
    assert min(numerator) == p < min(denominator) and numerator[p] == -1
    poly = fmpz_poly.cyclotomic(3*5*7)
    assert poly.coeffs()[:4] == [1, 1, 1, 0]
    x = arb(1)
    terms = mobius([(p, 1), (q, 1), (r, 1)])
    raw = radial(terms, x)
    surrogate = radial([(1, 1), (n, -1)], x)
    assert abs(surrogate - arb(n).log() + correction(x/n)) < arb(2)**-180
    assert abs(raw) < arb(1)/(12*(p-1))
    print("Reduced triprime, first different degree, radial reading and prime surrogate in bits",
          n, p, float(raw/arb(2).log()), float(surrogate/arb(2).log()))
    print("Balanced triprime conditional lower exponent at target", (M+28)//3 - 1)


if __name__ == "__main__":
    ctx.prec = 320
    ctx.threads = 1
    start = process_time()
    check_small()
    timed()
    scaled()
    triprime()
    print("CPU seconds", round(process_time()-start, 4))
