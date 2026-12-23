"""Tempering controls for the common-idempotent partition function."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import comb, gcd, isqrt, prod
from random import Random
from time import process_time

Y = 948_967_414
M = 332_192_807
LOW = 43_124
HIGH = 11_143_592
N = LOW+HIGH


def margins():
    assert (4*(M+63)+1).bit_length() == 31
    for d, b, c, e, gap in ((5, 7, 6, 11, 0.000646), (8, 11, 8, 15, 8.5e-8)):
        low = max(Fraction(1, 2**(4*d+b)), Fraction(2, 2**(7*d-b)))
        high = max(Fraction(1, 2**(4*c+e)), Fraction(2, 2**(8*c-e)))
        error = LOW*low+HIGH*high
        assert error < gap
        print("Dimensions, whole-pool error", d, c, float(error))
    err = N*Fraction(sum(comb(19, j)*31**(19-j) for j in range(10, 20)), 32**19)
    assert err < Fraction(709, 10**6)
    assert Y**7 > 24*8*2**201
    cold = Fraction(114, 100*Y**6)
    print("Majority error, first opportunity, observations for 50%",
          float(err), float(cold), float(1/(2*cold)))


def local_flow():
    # Explicit constrained idempotents and frozen-coordinate heat baths.
    total = 0
    for n, factors, d in ((15, (3, 5), 3), (21, (3, 7), 3), (45, (9, 5), 2)):
        roots = [e for e in range(n) if (e*e-e) % n == 0]
        states = []
        for xs in product(range(n), repeat=d):
            g = gcd(n, *xs)
            count = sum((g*e) % n == 0 for e in roots)
            states.append((xs, g, count))
        for t in (0, 1, 5, 11, 20):
            z = sum(count**t for xs, g, count in states)
            assert z == prod(q**d-1+(1 << t) for q in factors)
            for q in factors:
                active = sum(count**t for _, g, count in states if g % q == 0)
                alpha = Fraction(1 << t, q**d-1+(1 << t))
                assert Fraction(active, z) == alpha
                for k in range(1, d):
                    sums = [Counter(), Counter()]
                    for xs, g, count in states:
                        sums[g % q == 0][xs[k:]] += count**t
                    flow = sum(Fraction(v*sums[0][row], v+sums[0][row])
                               for row, v in sums[1].items()) / z
                    assert flow == alpha*Fraction(q**k-1, q**k-1+(1 << t))
                    assert flow <= Fraction(q**k-1, q**d-1)
                    total += 1
    print("Literal block-flow identities", total)


def factors(n):
    out = []
    for p in range(3, isqrt(n)+1, 2):
        q = 1
        while n % p == 0:
            n //= p
            q *= p
        if q != 1:
            out.append((p, q))
    if n != 1:
        out.append((n, n))
    return out


def law(powers, t):
    uniform = zero = 1
    for p, q in powers:
        den = q**8-1+(1 << t)
        uniform *= Fraction(q**8-(q//p)**8, den)
        zero *= Fraction(1 << t, den)
    return uniform, zero, 1-uniform-zero


def binary_success(n, powers):
    def visit(lo, hi):
        if lo > hi:
            return 0
        t = (lo+hi)//2
        unit, zero, proper = law(powers, t)
        return proper+unit*visit(t+1, hi)+zero*visit(lo, t-1)
    return visit(0, 4*n.bit_length())


def factor_bounds():
    results, pairs = [], []
    for n in range(3, 512, 2):
        powers = factors(n)
        if len(powers) < 2:
            continue
        assert prod(q for _, q in powers) == n
        result = binary_success(n, powers)
        assert result >= Fraction(4, 9)
        results.append((result, n))
        if len(powers) == 2:
            chance = law(powers, (n**4).bit_length()-1)[2]
            assert chance >= Fraction(4, 9)
            pairs.append((chance, n))
    for values in (results, pairs):
        worst, n = min(values)
        print("Checks, minimum success, modulus", len(values), float(worst), n)


def passage(q, d, t):
    # Difference of consecutive expected hitting times from the first-step equations.
    beta = Fraction(1 << t, q-1+(1 << t))
    delta, total = 0, 0
    for z in range(d):
        up = Fraction(d-z, d)*(beta if z == d-1 else Fraction(1, q))
        down = Fraction(z*(q-1), d*q)
        delta = (1+down*delta)/up
        total += delta
    assert delta == Fraction(q**d-1, q-1)/beta
    return total


def temper(q, d, sweeps, seed):
    """Uniform initial replicas. Exact one-site heat baths and adjacent exchanges."""
    rng = Random(seed)
    threshold = (q**d-2).bit_length()
    top = threshold+4
    replicas = [[rng.randrange(q) for _ in range(d)] for t in range(top+1)]
    activations = top_count = 0
    for sweep in range(sweeps):
        for t, row in enumerate(replicas):
            pos = rng.randrange(d)
            was = not any(row)
            row[pos] = 0
            if any(row):
                row[pos] = rng.randrange(q)
            else:
                ticket = rng.randrange((1 << t)+q-1)
                row[pos] = ticket+1 if ticket < q-1 else 0
            activations += int(not was and not any(row))
        for i in range(sweep % 2, top, 2):
            a, b = replicas[i:i+2]
            # Moving a zero tuple down one temperature costs exactly a factor two.
            if not any(a) or any(b) or rng.getrandbits(1):
                replicas[i], replicas[i+1] = b, a
        top_count += int(not any(replicas[-1]))
    exact = Fraction(1 << top, (1 << top)+q**d-1)
    return top+1, activations, top_count, float(exact)


if __name__ == "__main__":
    start = process_time()
    margins()
    local_flow()
    factor_bounds()
    for q in (3, 5, 17, 257):
        t = (q**8-2).bit_length()
        print("q, critical t, expected first passage, replicas, births, top visits, equilibrium",
              q, t, float(passage(q, 8, t)), *temper(q, 8, 1000, 20261228+q))
    print("CPU", process_time()-start)
