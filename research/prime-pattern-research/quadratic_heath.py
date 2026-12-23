"""Small exact Dirichlet controls and a prime-power certificate on the raw grid."""

from collections import Counter
from math import comb, gcd, isqrt, prod
from time import process_time

from flint import ctx, fmpz

from quadratic_log import FIRST, M, SIZE, mobius
from quadratic_queries import BITS, convolve, is_prime
from structure import primes_through

LIMIT = 2048
MOD = 2**40
DELTA = [0, 1]+[0]*(LIMIT-1)
UNIT = [int(i % 3 != 0) for i in range(LIMIT+1)]


def combine(a, b, factor=1):
    return [(x+factor*y) % MOD for x, y in zip(a, b)]


def multiply(a, b):
    return convolve(a, b, MOD)


def dilate(a, k):
    output = [0]*len(a)
    for n in range(1, len(a)):
        if n**k >= len(a):
            break
        output[n**k] = a[n]
    return output


def heath_brown():
    mu = mobius(LIMIT)
    additive = [0]*(LIMIT+1)
    target = [0]*(LIMIT+1)
    for r in primes_through(LIMIT):
        if r % 3 != 2:
            continue
        q = r
        while q <= LIMIT:
            target[q] = 1
            for n in range(q, LIMIT+1, q):
                additive[n] += UNIT[n]
            q *= r
    full = [m*u for m, u in zip(mu, UNIT)]
    assert multiply(full, additive) == target
    for y, k in ((1, 2), (2, 4), (4, 4), (3, 5), (2, 8), (8, 4)):
        h = [v if i <= y else 0 for i, v in enumerate(full)]
        residual = combine(DELTA, multiply(UNIT, h), -1)
        geometric = [0]*(LIMIT+1)
        expanded = [0]*(LIMIT+1)
        power = DELTA
        first = column = multiply(additive, h)
        base = multiply(UNIT, h)
        for j in range(1, k+1):
            geometric = combine(geometric, multiply(first, power))
            power = multiply(power, residual)
            expanded = combine(expanded, column, (-1)**(j+1)*comb(k, j))
            column = multiply(column, base)
        error = multiply(target, power)
        assert geometric == expanded and combine(geometric, error) == target
        if k & (k-1) == 0:
            grouped = multiply(additive, dilate(h, k))
            exponent = 1
            while exponent < k:
                grouped = multiply(grouped, dilate(UNIT, exponent))
                exponent *= 2
            assert all((a-b) % 2 == 0 for a, b in zip(grouped, expanded))
            assert all((a-b) % 2 == 0 for a, b in zip(power, dilate(residual, k)))
        errors = [n for n, v in enumerate(error) if v % 2 and n % 3 == 2]
        if (y+1)**k > LIMIT:
            assert not any(error)
        print("Y, K, nonzero residuals, parity errors, first", y, k,
              sum(bool(v) for v in error), len(errors), errors[:3])
    selected = [int(d % 3 == 1 and mu[d] != 0) for d in range(LIMIT+1)]
    opposite = [int(d % 3 == 2 and mu[d] != 0) for d in range(LIMIT+1)]
    pos = multiply(UNIT, selected)
    neg = multiply(UNIT, opposite)
    eligible = range(2, LIMIT+1, 3)
    assert all(pos[n] == neg[n] and pos[n] % 2 == target[n] for n in eligible)
    print("Oriented parity checks", len(eligible))


def primitive_lifts():
    pairs, triples = [0]*(LIMIT+1), [0]*(LIMIT+1)
    for a in range(1, LIMIT+1):
        for b in range(1, LIMIT//a+1):
            g = gcd(a, b)
            pairs[a*b] += g == 1
            for c in range(1, LIMIT//(a*b)+1):
                triples[a*b*c] += gcd(g, c) == 1
    v = [(z-d)//2 for z, d in zip(pairs, DELTA)]
    w = [(z-d)//3 for z, d in zip(triples, DELTA)]
    assert all(2*x+d == z for x, d, z in zip(v, DELTA, pairs))
    assert all(3*x+d == z for x, d, z in zip(w, DELTA, triples))
    v2 = multiply(v, v)
    v3 = multiply(v, v2)
    w2 = multiply(w, w)
    squared = multiply(pairs, pairs)
    fourth = multiply(squared, squared)
    count = primes = 0
    power_errors = []
    for n in range(2, LIMIT+1):
        parts = [int(e) for _, e in fmpz(n).factor()]
        assert squared[n] == 4**len(parts)*prod(parts)
        assert fourth[n] == prod(8*e*(e*e+2)//3 for e in parts)
        assert squared[n] % 4 == fourth[n] % 8 == 0
        prime = is_prime(n)
        answers = ((v[n]-v2[n]+4*v3[n]) % 8, (w[n]+3*w2[n]) % 9,
                   squared[n]//4 % 4, fourth[n]//8 % 8)
        if gcd(*parts) > 1:
            if answers[:2] != (0, 0):
                power_errors.append((n, answers))
            continue
        assert all(value == prime for value in answers)
        count += 1
        primes += prime
    print("Nonpowers, primes, proper-power log failures, first", count, primes,
          len(power_errors), power_errors[:2])


def raw_lifts():
    """Lift each simple root in the label coordinate until outside the raw interval."""
    start = process_time()
    histogram = Counter()
    thresholds = (211, 956, 2**20)
    maxima = {t: 0 for t in thresholds}
    extra = 0
    for r in primes_through(thresholds[-1]):
        if r <= 29 or pow(-58, (r-1)//2, r) != 1:
            continue
        root = int(fmpz(-58).sqrtmod(r))
        slope = pow(pow(2, (M-1)//2, r)*root, -1, r)
        best = 0
        for sign in (-1, 1):
            i = (sign*slope-FIRST)*pow(6, -1, r) % r
            power, modulus = 1, r
            scale = 29*pow(2, M, r*r)
            derivative = pow(12*scale*(FIRST+6*i), -1, r)
            while i < SIZE:
                best = max(best, power)
                if power > 1:
                    extra += 1
                    scale = 29*pow(2, M, modulus*r)
                value = 1+scale*(FIRST+6*i)**2
                assert value % modulus == 0
                i += modulus*(-(value//modulus)*derivative % r)
                modulus *= r
                power += 1
                assert power < 16
        histogram[best] += 1
        for t in thresholds:
            if r <= t:
                maxima[t] = max(maxima[t], best)
    assert 20*2**24 > BITS and max(histogram) < 2**24
    print("Lifts, split primes, maximum histogram, small maxima, CPU", extra,
          sum(histogram.values()), sorted(histogram.items()), maxima, process_time()-start)
    for k in (2**24, 7**9):
        assert k > BITS//25 and k >= 2**24
        print("K, prime bit or digit modulus", k, 2*k if k % 2 == 0 else 7*k)


if __name__ == "__main__":
    ctx.threads = 1
    heath_brown()
    primitive_lifts()
    raw_lifts()
