"""A reciprocal-series signal for prime labels across the divisor grid."""
from math import log, prod
from time import process_time

import numpy as np
from flint import ctx, fmpq, fmpz

from grid_reuse_subset import M, divisors, saved_factors
from grid_strip_holdout import small_primes


Q = 1_099_511_627_581


def ratios(primes, modulus):
    values = np.empty(3**len(primes), dtype=np.int64)
    values[0] = 1
    width = 1
    for p in primes:
        for j, scale in enumerate((p % modulus, pow(p, -1, modulus)), 1):
            values[j*width:(j+1)*width] = np.fromiter(
                (int(n)*scale % modulus for n in values[:width]),
                dtype=np.int64, count=width)
        width *= 3
    return values


def injective(primes, modulus):
    left = ratios(primes[:13], modulus)
    left.sort()
    right = ratios(primes[13:], modulus)
    right.sort()
    counts = np.searchsorted(left, right, side="right") - np.searchsorted(left, right)
    return int(counts.sum())

def locate(first, second, size, primes):
    if size == 0:
        return []
    if size == 1:
        roots = [first]
    else:
        assert size == 2
        gap = int(fmpz((2*second-first*first) % Q).sqrtmod(Q))
        roots = [(first+sign*gap)*pow(2,-1,Q) % Q for sign in (-1,1)]
    left = {n % Q:n for n in divisors(primes[:13])}
    right = [(pow(n, -1, Q), n) for n in divisors(primes[13:])]
    return sorted(left[x*t % Q]*n for t, n in right for x in roots if x*t % Q in left)


def full():
    factors = saved_factors()
    r = prod(factors)
    assert r.bit_length() == 4390 and fmpz(Q).is_prime()
    assert injective(factors, Q) == 1
    tests = [[], [r], [factors[0], r], [prod(factors[:15]), prod(factors[11:])],
             [prod(factors[::2]), prod(factors[1::2])]]
    for hits in tests:
        first = sum(hits) % Q
        second = sum(v*v for v in hits) % Q
        assert locate(first, second, len(hits), factors) == sorted(hits)
    print("Distinct tags, tag modulus, locator controls", 1 << len(factors), Q, len(tests))
    # Lower bound on the exact denominator of [z^R](1/G).
    for p in small_primes(200_000):
        assert (1+pow(2, M, p)*pow(r, 3, p)) % p
    bits = M+4*r.bit_length()
    assert bits < 17*20_000_000 and log(100) < 4.606
    assert 480*(1/200_000 + 4.606/2310) < 0.96
    assert M*100 - 96*bits > 100*(1 << 23)
    print("Exact denominator log2 exceeds 2^", r.bit_length()-1+23)


def reciprocal(step, index):
    g = [fmpq(1, 1 + step*j) for j in range(index+1)]
    h = [fmpq(1)]
    for n in range(1, index+1):
        h.append(-sum(g[j]*h[n-j] for j in range(1, n+1)))
    terms = [-h[index], sum(h)/step]
    for degree in (1, 2):
        weighted = sum((index-j)**degree*x for j, x in enumerate(h))
        terms.append((weighted-terms[-1])/step)
    for degree in range(4):
        assert terms[degree] == sum(j**degree*g[j]*h[index-j] for j in range(1,index+1))
    return terms


def reduced():
    cases = labels = primes = extra = many = 0
    started = process_time()
    for r in (3, 5, 7, 9, 11, 13, 15, 21, 25, 27, 33):
        values = [v for v in range(1,r+1) if r % v == 0]
        for exponent in range(4, 15):
            for scale in (1, r**3):
                step = scale << exponent
                total = step*r
                if total > 100_000 or step < 512:
                    continue
                q = 7
                ell = step % q
                if step <= 2*sum(v*(1+ell*v) for v in values):
                    continue
                assert total//q > r*(total+1).bit_length()
                hits = [v for v in values if fmpz(1+step*v).is_prime()]
                extra += sum(fmpz(1+step*v).is_prime() for v in range(1,r) if r%v)
                cases += 1
                labels += len(values)
                primes += len(hits)
                many += len(hits) >= 2
                terms = reciprocal(step, r)
                common = fmpz.fac_ui(total)
                for degree in range(3):
                    weighted = terms[degree] + (ell*terms[degree+1] if degree else 0)
                    signal = common*weighted
                    correction = sum(fmpq(v**degree*(1+ell*v if degree else 1),
                                           1+step*v) for v in hits)
                    rounded = (signal + fmpq(1, 2)).floor()
                    assert signal + correction == rounded
                    modulus = q if degree else 16
                    assert rounded % modulus == sum(v**degree for v in hits) % modulus
    assert (cases, labels, primes, many, extra) == (45, 99, 14, 3, 29)
    print("Reduced instances, labels, hits, multi-hit cases, irrelevant primes, CPU",
          cases, labels, primes, many, extra, process_time()-started)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    started = process_time()
    reduced()
    full()
    print("CPU seconds", process_time()-started)
