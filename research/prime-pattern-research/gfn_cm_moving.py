"""Exact controls on moving signs around the square-predecessor midpoint."""

from collections import Counter
from fractions import Fraction
from math import gcd, lcm

import numpy as np

from gfn_cm_trace import fields, squares
from structure import primes_through


def v2(n):
    return (n & -n).bit_length()-1


def odd_exponent(m):
    # A common exponent for units modulo the odd part of M².
    power = 1
    for prime in primes_through(m):
        if prime == 2 or m % prime:
            continue
        order = prime-1
        t = m*m
        while t % (prime*prime) == 0:
            t //= prime
            order *= prime
        power = lcm(power, order)
    return power


def negative_iterate(m, q, power):
    s = v2(m)
    j = 2*s-1-v2(q*q-1)
    if j <= 0:
        return False
    t = (power >> v2(power)) << j
    return pow(q, t, m*m//2) == 1+m*m//4


def verify_field(m, literal, minima):
    p, n, width = m*m+1, m*m//2, (m & -m)//2
    power = odd_exponent(m)
    tally = Counter(fields=1)
    if literal:
        table, _ = squares(p)
        chi = 2*np.asarray(table, dtype=np.int64)-1
        chi[0] = 0
        xs = np.flatnonzero(chi == -1)
        f = chi[(1-xs*xs) % p]
        positive = (chi[xs-1] == 1) & (chi[xs+1] == -1)
        negative = (chi[xs-1] == -1) & (chi[xs+1] == 1)
        assert len(xs) == n and np.count_nonzero(positive) == np.count_nonzero(negative) == n//4
        assert np.array_equal(positive | negative, f == -1)
        assert np.all(chi[(1-xs[positive]) % p] == 1)
        assert np.all(chi[(1-xs[negative]) % p] == -1)
        assert np.all(f[positive | negative] == -1)
        # −1/x in the same sorted support, computed independently of the sign table.
        targets = np.array([(-pow(int(x), -1, p)) % p for x in xs])
        inv = np.searchsorted(xs, targets)
        assert np.array_equal(xs[inv], targets)
        assert np.array_equal(positive[inv], positive) and np.array_equal(negative[inv], negative)
        factors = [q for q in primes_through(m) if m % q == 0]
        generator = next(g for g in range(2, p)
                         if all(pow(g, (p-1)//q, p) != 1 for q in factors))
        moving = np.array([pow(int(x), m-width, p) for x in xs])
        correlations = {}
    for k in range(-width, width+1):
        e = m+k
        if literal:
            current = moving
            moving = moving*xs % p
        if not k:
            continue
        even_e = e if e % 2 == 0 else 2*e
        q = even_e//2
        g = gcd(even_e, m*m)
        assert 2 <= g <= 2*k*k and n % g == 0
        assert v2(e) == v2(abs(k))
        if g == 2:
            assert q > 1
            if v2(m) >= 3:
                assert v2(q*q-1) <= v2(m)+1
            proof = "iterate" if negative_iterate(m, q, power) else "uncovered_unit"
        else:
            proof = "translate" if 8*g <= m else "uncovered_large"
        tally[proof] += 1
        if not literal:
            continue
        raw = chi[(1-current) % p]
        even = raw
        if e % 2:
            even = chi[(1-current*current) % p]
            assert np.array_equal(even, -raw*raw[inv])
            tally["odd"] += 1
        assert np.all(even != 0)
        if g == 2:
            assert int(even.sum()) == 0
            if proof == "iterate":
                assert np.any(f != chi[(1+xs*xs) % p])
        else:
            if g not in correlations:
                w = pow(generator, (p-1)//g, p)
                assert w*w % p != 1 and chi[w] == 1
                shifted = w*xs % p
                other = chi[(1-shifted*shifted) % p]
                corr = int(f @ other)
                assert (2*abs(corr)-1)**2 <= 49*p
                assert 4*np.count_nonzero((f < 0) | (other < 0)) == 3*n-corr
                correlations[g] = corr
            if proof == "translate":
                assert (n-correlations[g])**2 > 4*g*g*p
        assert int(even.sum())**2 <= g*g*(p-n//g)
        for branch in (positive, negative):
            for coefficient in (1, -1):
                signs = chi[(current[branch]-coefficient) % p]
                assert np.all(signs != 0)
                minority = (len(signs)-abs(int(signs.sum())))//2
                assert minority > 0
                result = (Fraction(minority, len(signs)), m, e, coefficient)
                record = minima.get(proof)
                if record is None or result < record:
                    minima[proof] = result
            tally["branches"] += 1
        tally["nonsquare_inputs"] += n
    return tally


def run():
    small, large = Counter(), Counter()
    minima = {}
    for m in fields(1200):
        if m <= 256:
            small.update(verify_field(m, True, minima))
        else:
            large.update(verify_field(m, False, minima))
    print("Direct", dict(small))
    print("Exponent only", dict(large))
    print("Smallest unit-coefficient minorities", minima)
    for v in range(1, 11):
        s = v << 22
        assert 2*s-1+3 < 39*(1 << 22)
        assert s-2 > 18
        print("Shift, log2 offset radius", v, s-1)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable sign and iterate checks")
    run()
