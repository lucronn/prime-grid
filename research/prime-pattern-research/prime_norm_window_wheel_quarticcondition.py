"""Certified marginal bounds after arbitrary dense conditioning on deep sieve phases."""

from fractions import Fraction
from itertools import combinations
from math import exp, factorial, fsum, gcd, log, prod

import prime_norm_window_wheel_quarticwheelcap as cap


INVERSE_DENSITIES = (1, 2, 3, 4, 5, 8, 16)
TOP = 117_000_000
NOMINAL = Fraction(9115, 10**11)


def grid(base):
    # As K and the shell penalty both increase by h, the original
    # directed benefit is evaluated at the single argument h*d.
    weight = [1.]*(cap.BOUND+1)
    constant = 1-5/3832
    for p in base:
        if p > 2:
            constant *= 1-1/(p-1)
    for p in cap.primes_to(cap.BOUND)[1:]:
        ratio = (p-1)/(p-2) if p in base else 0
        for d in range(2*p, cap.BOUND+1, 2*p):
            weight[d] *= ratio
    for h in INVERSE_DENSITIES:
        main = fsum(constant*weight[d]/d*cap.benefit(h*d, log)
                    for d in range(2, cap.BOUND//h+1, 2))
        upper = TOP/log(cap.LIMIT)*exp(.023+.0026-main)
        print("inverse density, integral, multiplier, union", h,
              round(main, 10), round(upper, 3), round(3*upper*float(NOMINAL), 9))


def uniform_errors():
    # For Q = 2^64 use log Q < 45. The integral comparison gives
    # sum_{q|M} 1/(q-1) < 46. Bound all log and power tails outwards.
    assert cap.exp_lower(Fraction(45)) > 2**64
    assert Fraction(22, 21)**64 > 2
    assert 1/(1-Fraction(11, 21)) == Fraction(21, 10)
    assert Fraction(21, 10)*2*4*45/64 < 12
    assert Fraction(3000, 64)-12 > 34
    assert cap.exp_lower(Fraction(34)) > 10**14
    # exp(48) < 3^48 suffices to handle all divisor weights.
    truncation = Fraction(3**48 * 46**300, factorial(300))
    assert (1+2**64)*truncation < Fraction(1, 10**60)
    assert 3000+2*(3000+45+16545)+10 < 43000
    # n choices, product r choices, index choices, error per term and blocks.
    assert 3000+13500+46+3000+2+19+22-180000//2 < -70000
    # Earlier small-index debit plus medium/large tails and all new errors.
    # Use the old P for an upper bound, and the old K after the density charge.
    assert cap.exp_lower(Fraction(647, 100)) > Fraction(cap.HIGH, cap.LOW)
    assert Fraction(174, 10**6)*Fraction(647, 100)+Fraction(14, 10000)+Fraction(1, 10**6) < Fraction(26, 10000)
    print("Bonferroni width with all small-index losses", float((1+2**64)*truncation))


def directed_sum(base, h):
    # Uncapped unit masses. First form the common lower constant exactly,
    # then apply the upward factors only on the prime support of d.
    constant = Fraction(3827, 3832)
    for p in base:
        if p != 2:
            constant *= Fraction(p-2, p-1)
    total = 0
    for d in range(2, cap.BOUND//h+1, 2):
        remaining = d
        while remaining%2 == 0:
            remaining //= 2
        weight = cap.SCALE
        for p in cap.ODD_TRIAL:
            if p*p > remaining:
                break
            if remaining%p == 0:
                assert p in base
                weight = weight*(p-1)//(p-2)
                while remaining%p == 0:
                    remaining //= p
        if remaining > 1:
            if remaining not in base:
                continue
            weight = weight*(remaining-1)//(remaining-2)
        weight = weight*constant.numerator//(d*constant.denominator)
        total += weight*cap.directed(h*d)
    return total


def certificate(base):
    cap.check_constants(base)
    uniform_errors()
    assert cap.exp_lower(Fraction(1857, 100)) > cap.HIGH
    total = directed_sum(base, 4)
    assert 1000*total > 1726*cap.SCALE**2
    multiplier = 1_814_000
    assert multiplier*17*cap.LOG_TWO*cap.exp_lower(Fraction(17004, 10000)) > TOP*cap.SCALE
    union = 3*multiplier*NOMINAL
    assert union < Fraction(1, 2)
    print("directed integral numerator at scale 10^48", total)
    print("multiplier, three-slot union", multiplier, float(union))


def gcd_tests():
    from math import comb

    trials = widths = 0
    for modulus in (12, 60, 210, 420, 2310):
        factors = [p for p in (2, 3, 5, 7, 11) if modulus%p == 0]
        for n in range(1, modulus+1):
            if modulus%n:
                continue
            extra = [p for p in factors if (modulus//n)%p == 0]
            subsets = [[n*prod(chosen) for chosen in combinations(extra, k)]
                       for k in range(len(extra)+1)]
            for t in range(n, modulus+1, n):
                if modulus%t:
                    continue
                good = int(gcd(t, modulus) == n)
                count = sum(t%(p*n) == 0 for p in extra)
                for k in (1, 3, 5):
                    terms = [sum(t%q == 0 for q in subset) for subset in subsets]
                    lower = sum((-1)**j*v for j, v in enumerate(terms[:k+1]))
                    upper = lower + comb(count, k+1)
                    assert lower <= good <= upper
                    widths += upper != lower
                    trials += 1
    print("integer gcd brackets, positive widths", trials, widths)


def lifts():
    tests = groups = wrong = total_subsets = 0
    example = None
    for p in cap.primes_to(113)[1:]:
        order = next(k for k in range(1, p) if pow(-2, k, p) == 1)
        index = (p-1)//order
        for v, sign in ((-21, -1), (59, 1), (94, 1), (-154, 1)):
            roots = {x for x in range(1, p) if (x**4+sign*x**3+v*x*x+1)%p == 0}
            if not roots:
                continue
            for w, size in ((2, 3), (4, 3), (6, 6), (10, 5), (12, 4), (14, 6)):
                M = w*size
                d = gcd(w, p-1)
                n = gcd(M, p-1)
                for b in (0, 1):
                    def count(a, step):
                        return sum(pow(-2, a, p)*pow(z, step, p)%p in roots
                                   for z in range(1, p))

                    coarse = count(b, d)
                    values = [count(b+w*j, n) for j in range(size)]
                    agree = sum(values) == size*coarse
                    tests += 1
                    if gcd(index, n//d) != 1:
                        if not agree:
                            wrong += 1
                            if example is None:
                                example = (p, v, sign, w, M, b, d, n, index, coarse, values)
                        continue
                    assert agree
                    groups += 1
                    for width in range(1, size+1):
                        for subset in combinations(values, width):
                            assert sum(subset) <= size*coarse
                            total_subsets += 1
                    if gcd(M*index, p-1) == n:
                        # A full exponent orbit gives the same conditional fraction.
                        for j, proxy in enumerate(values):
                            actual = sum(pow(-2, b+w*j+M*k, p) in roots for k in range(order))
                            assert (p-1)*actual == order*proxy
    assert wrong and groups and total_subsets
    print("lifts, coprime, selected subsets, failed negative controls",
          tests, groups, total_subsets, wrong)
    print("first counterexample without the index restriction", example)


if __name__ == "__main__":
    base = cap.census()
    grid(base)
    certificate(base)
    gcd_tests()
    lifts()
