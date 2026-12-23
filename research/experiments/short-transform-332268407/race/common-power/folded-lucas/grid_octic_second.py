"""A norm-one power average for counting prime labels on the octic grid."""
from collections import Counter
from itertools import combinations
from math import gcd, isqrt, prod
from time import process_time

import numpy as np
from flint import ctx, fmpz

from grid_octic import COUNT, FIRST, R, STEP, small_primes, value
from grid_octic_row import controls, valuation
from proth_eta_onepole import class_number


def sign(d):
    assert d % 7
    return 1 if d % 7 in (1, 2, 4) else -1


def selected(n, ell):
    return pow(n, (ell-1)//2, ell) == ell-1


def coverage():
    remaining = np.ones(COUNT, dtype=bool)
    fields = []
    for ell in small_primes(997):
        if ell % 8 != 5 or class_number(7*ell) % 4 != 2:
            continue
        fields.append(ell)
        step = pow(2, R, ell)
        for j in range(ell):
            if selected(value(step*(FIRST+STEP*j) % ell), ell):
                remaining[j::ell] = False
        print("Auxiliary, odd class multiplier, remaining",
              ell, class_number(7*ell)//2, int(remaining.sum()))
    assert len(fields) == 23 and not remaining.any()
    h, k = 8*R//3 + 80, 3*R + 3
    assert h + 46 < k - 1 and k % 2 == 1
    print("Full k, L and squarings after cubing", k, k-1, (k-1)//2-2)


def powered_trace(trace, level, modulus):
    """Given u+1/u, return u^m+u^(-m) for m=3*2^(level/2-2)."""
    assert level >= 6 and level % 2 == 0
    result = (trace**3 - 3*trace) % modulus
    for _ in range(level//2 - 2):
        result = (result*result - 2) % modulus
    return result


def direct_average(d, level, modulus):
    """For -35 the ideals correspond directly to x²+35y²=4d² up to sign."""
    assert gcd(d, 70) == 1
    count = total = 1
    inverse = pow(d, -1, modulus)
    for y in range(1, isqrt(4*d*d//35) + 1):
        square = 4*d*d - 35*y*y
        x = isqrt(square)
        if x*x == square:
            total += powered_trace(x*inverse % modulus, level, modulus)
            count += 2
    return total*pow(count, -1, modulus) % modulus


def prime_trace(p, delta, s, modulus):
    """Small controls only. Use a supplied prime, and a shortest ideal vector."""
    if pow(-delta, (p-1)//2, p) == p-1:
        return None
    c = (delta+1)//4
    norm = p**(2*s)
    root = (1 + int(fmpz(-delta).sqrtmod(p))) * pow(2, -1, p) % p
    power = p
    while power < norm:
        power = min(power*power, norm)
        root = (root - (root*root-root+c)*pow(2*root-1, -1, power)) % power
    assert (root*root-root+c) % norm == 0

    def dot(u, v):
        a, b = u
        x, y = v
        return 2*a*x + a*y + b*x + 2*c*b*y

    u, v = (norm, 0), (-root, 1)
    while True:
        if dot(u, u) > dot(v, v):
            u, v = v, u
        length, cross = dot(u, u), dot(u, v)
        if 2*abs(cross) <= length:
            break
        multiple = (2*cross + length)//(2*length)
        v = (v[0] - multiple*u[0], v[1] - multiple*u[1])
    a, b = u
    assert dot(u, u) == 2*norm and (a+b*root) % norm == 0
    return (2*a+b)*pow(p**s, -1, modulus) % modulus


def averages(p, e, ell, level, modulus):
    trace = prime_trace(p, 7*ell, class_number(7*ell)//2, modulus)
    if trace is None:
        return [1]*(e+1)
    trace = powered_trace(trace, level, modulus)
    previous, term = 2, trace
    result = [1]
    total = 1
    for j in range(1, e+1):
        total = (total + term) % modulus
        result.append(total*pow(2*j+1, -1, modulus) % modulus)
        previous, term = term, (trace*term-previous) % modulus
    return result


def direct_checks():
    level, modulus = 8, 1 << 48
    checked = 0
    for d in range(1, 1001, 2):
        if gcd(d, 35) != 1:
            continue
        actual = direct_average(d, level, modulus)
        local = [averages(int(p), int(e), 5, level, modulus)[-1]
                 for p, e in fmpz(d).factor()]
        assert actual == prod(local) % modulus
        assert (actual-1) % (1 << level) == 0
        checked += 1
    p = value(4)
    assert fmpz(p).is_prime() and selected(p, 5) and sign(p) == -1
    average = direct_average(p, level, modulus)
    assert average == averages(p, 1, 5, level, modulus)[1]
    assert valuation(abs(1-p)) == 11 and valuation(abs(1-p*average)) == level
    print("Direct small averages and octic prime", checked, p)


def batches(table, k, ell):
    """Compare the ordinary divisor sums and local products over every subset."""
    assert class_number(7*ell) % 4 == 2
    level = k-2
    choices = [v for v in table if selected(value(v << ((k-3)//3)), ell)]
    components = sum((table[v][0] for v in choices), Counter())
    modulus = 1 << (k*len(choices) + 128)
    weights = {p: averages(p, e, ell, level, modulus) for p, e in components.items()}
    checked = visits = 0
    for size in range(len(choices)+1):
        for subset in combinations(choices, size):
            hits = sum(table[v][1] for v in subset)
            factors = sum((table[v][0] for v in subset), Counter())
            terms = [(1, 1)]
            local = 1
            for p, e in factors.items():
                row = weights[p][:e+1]
                x = sign(p)*p
                ordinary = sum(x**j for j in range(e+1))
                modified = sum(x**j*weight for j, weight in enumerate(row))
                assert valuation(abs(ordinary)) < level or (e == 1 and
                    valuation(abs(ordinary)) == k and valuation(abs(row[1]-1)) == level)
                local = local*modified % modulus
                terms = [(d*p**j, a*w % modulus)
                         for d, a in terms for j, w in enumerate(row)]
            standard = sum(sign(d)*d for d, _ in terms) % modulus
            weighted = sum(sign(d)*d*a for d, a in terms) % modulus
            assert weighted == local and standard and weighted
            assert valuation(standard)-valuation(weighted) == (k-level)*hits
            visits += len(terms)
            checked += 1
    print("Auxiliary, inputs, subsets, visits", ell, choices, checked, visits)


def main():
    ctx.threads = 1
    start = process_time()
    coverage()
    direct_checks()
    for table, _, k in controls():
        for ell in ((61, 157, 661) if k == 282 else (733,)):
            batches(table, k, ell)
    print("CPU seconds", round(process_time()-start, 3))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
