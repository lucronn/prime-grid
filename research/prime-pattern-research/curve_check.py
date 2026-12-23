"""Trace, order and small-population checks for the screen in curve.md."""

from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import gcd, isqrt
from random import Random

from binary_rank import timed
from order_check import population, report
from structure import primes_through


@cache
def kronecker(discriminant):
    """Sum reciprocal automorphism counts over all reduced forms."""
    total = Q(0)
    for a in range(1, isqrt(-discriminant//3) + 1):
        for b in range(1-a, a+1):
            c, remainder = divmod(b*b - discriminant, 4*a)
            if remainder or c < a or (c == a and b < 0):
                continue
            units = 6 if a == b == c else 4 if a == c and b == 0 else 2
            total += Q(1, units)
    return total


def trace_controls(counts):
    for q in primes_through(37)[2:]:
        squares = Counter(y*y % q for y in range(q))
        traces = Counter()
        singular = 0
        for a, b in product(range(q), repeat=2):
            affine = sum(squares[(x**3+a*x+b) % q] for x in range(q))
            if (4*a**3 + 27*b*b) % q:
                traces[q-affine] += 1
            else:
                singular += affine
        limit = isqrt(4*q)
        for t in range(-limit, limit+1):
            assert traces[t] == (q-1)*kronecker(t*t - 4*q)
            counts["trace_classes"] += 1
        assert sum(traces.values()) == q*(q-1)
        assert singular + sum((q-t)*n for t, n in traces.items()) == q**3
        assert singular <= 2*q*q
        counts["weierstrass_models"] += q*q
        counts["singular_triples"] += singular


def bad_product(s):
    square = s*s
    return s*(square-1)*(square-25)*(square-9)*(9*square-25)*(square*square-25)


def curve_at(s, q):
    """Independent field construction from u=s^2-5 and v=4s."""
    u, v = (s*s-5) % q, 4*s % q
    if u*v == 0:
        return None
    x = pow(u * pow(v, -1, q), 3, q)
    a = ((v-u)**3 * (3*u+v) * pow(4*u**3*v, -1, q) - 2) % q
    b = x*(x*x + a*x + 1) % q
    if not b or (a*a-4) % q == 0:
        return None
    return x, a, b


def affine_multiple(index, curve, q):
    x, a, b = curve
    point = (x, 1)

    def add(left, right):
        if left is None:
            return right
        if right is None:
            return left
        u, v = left
        w, z = right
        if u != w:
            slope = (z-v) * pow(w-u, -1, q) % q
        elif (v+z) % q == 0:
            return None
        else:
            slope = (3*u*u + 2*a*u + 1) * pow(2*b*v, -1, q) % q
        result = (b*slope*slope - a - u - w) % q
        return result, (slope*(u-result) - v) % q

    value = None
    for bit in bin(index)[2:]:
        value = add(value, value)
        if bit == "1":
            value = add(value, point)
    return value


def ladder(index, x, a, n):
    """Montgomery x-only ladder with fixed difference (x,1)."""
    left, right = (1, 0), (x, 1)
    for bit in bin(index)[2:]:
        u, v = left
        w, z = right
        middle = (pow(u*w-v*z, 2, n), x*pow(u*z-v*w, 2, n) % n)
        r, s = left if bit == "0" else right
        double = (pow(r*r-s*s, 2, n), 4*r*s*(r*r+a*r*s+s*s) % n)
        left, right = (double, middle) if bit == "0" else (middle, double)
    return left


def parameter_controls(counts):
    for q in primes_through(97):
        if q < 17:
            continue
        squares = Counter(y*y % q for y in range(q))
        traces = Counter()
        zeros = Counter()
        for s in range(q):
            curve = curve_at(s, q)
            assert (curve is None) == (bad_product(s) % q == 0)
            if curve is None:
                counts["bad"] += 1
                continue
            x, a, b = curve
            inverse = pow(b, -1, q)
            size = 1 + sum(squares[u*(u*u+a*u+1)*inverse % q] for u in range(q))
            assert size % 12 == 0
            traces[q+1-size] += 1
            for r in (*range(1, 13), 60, 420):
                expected = affine_multiple(r, curve, q)
                u, v = ladder(r, x, a, q)
                assert (u, v) != (0, 0) and (v == 0) == (expected is None)
                if expected is None:
                    zeros[r] += 1
                else:
                    assert (u - v*expected[0]) % q == 0
                counts["ladder"] += 1
        assert q - sum(traces.values()) <= 13
        assert all(hits <= 3*r*r - 3 for r, hits in zeros.items() if r < q)
        assert all(n <= 96*kronecker(t*t-4*q) for t, n in traces.items())
        counts["good"] += sum(traces.values())
        counts["infinity"] += sum(zeros.values())


def hasse_controls(counts):
    for exponent in (420, 60*37):
        divisors = [d for d in range(1, exponent+1) if exponent % d == 0]
        support = [p for p in primes_through(37) if exponent % p == 0]
        for q in primes_through(4096):
            if q < 17:
                continue
            medium = [d for d in divisors if d**3 >= q >= d*d]
            large = [p for p in support if p**6 > q]
            width = isqrt(4*q)
            orders = range(q+1-width, q+2+width)
            covered = 0
            for order in orders:
                if gcd(order, exponent)**3 < q:
                    counts["small_gcd"] += 1
                    continue
                if any(order % d == 0 for d in medium):
                    counts["medium_divisor"] += 1
                else:
                    assert any(order % p == 0 for p in large)
                    counts["large_prime"] += 1
                covered += 1
            upper = 0
            for d in medium + large:
                hits = (orders.stop-1)//d - (orders.start-1)//d
                assert hits <= 2*width//d + 1
                upper += hits
            assert covered <= upper


def draw(n, s):
    bad = gcd(bad_product(s), n)
    if bad != 1:
        return s, bad, True
    w = (s*s-5) * pow(4*s, -1, n) % n
    x = pow(w, 3, n)
    a = (1 - 6*w*w - 3*w**4) * pow(4*x, -1, n) % n
    _, z = ladder(420, x, a, n)
    return s, gcd(z, n), False


def distinct_factors(n, primes):
    for p in primes:
        if p*p > n:
            break
        if n % p == 0:
            yield p
            while n % p == 0:
                n //= p
    if n > 1:
        yield n


def main():
    controls, cost, totals = Counter(), Counter(), Counter()
    with timed(cost, "finite_checks"):
        trace_controls(controls)
        parameter_controls(controls)
        hasse_controls(controls)
    with timed(cost, "stage1"):
        rng = Random(20261216)

    def screen(initial, m, sign, cost, counts):
        with timed(cost, "stage1"):
            first = {n: draw(n, rng.randrange(n)) for n in initial}
            one = {n for n, (_, g, _) in first.items() if g in (1, n)}
        with timed(cost, "stage2"):
            second = {n: draw(n, rng.randrange(n)) for n in initial if n in one}
            both = {n for n, (_, g, _) in second.items() if g in (1, n)}
        with timed(cost, "affine_replay"):
            primes = primes_through(1 << m)
            for n in initial:
                factors = list(distinct_factors(n, primes))
                for rows in (first, second):
                    if n not in rows:
                        continue
                    s, g, bad = rows[n]
                    counts["draws"] += 1
                    counts["full_zeros"] += g == n
                    counts["setup_factors"] += bad and g != n
                    for q in factors:
                        curve = curve_at(s, q)
                        if bad:
                            hit = curve is None
                        else:
                            assert curve is not None
                            hit = affine_multiple(420, curve, q) is None
                        assert hit == (g % q == 0)
                        counts["reductions"] += 1
        return one, both

    for m, sign in product((10, 12, 14), (1, -1)):
        totals.update(population(m, sign, cost, controls, screen))
    report(totals, cost, controls)


if __name__ == "__main__":
    main()
