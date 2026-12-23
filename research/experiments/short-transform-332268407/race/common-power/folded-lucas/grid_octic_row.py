"""A power-of-two divisor row detecting prime labels in one octic batch."""
from collections import Counter
from itertools import combinations
from math import prod
from random import Random
from time import process_time

from flint import ctx, fmpz, fmpz_mod_poly_ctx, fq_default_ctx

from grid_octic import LAST, R, value

CHUNK = 40
BITS = 128
binary = fmpz_mod_poly_ctx(2)
z = binary([0, 1])
polynomial = z**BITS+z**7+z**2+z+binary([1])
assert polynomial.is_irreducible()
FIELD = fq_default_ctx(modulus=polynomial)


def valuation(n):
    assert n > 0
    return (n & -n).bit_length()-1


def bounds():
    """Integer exponent comparisons only at the prize scale."""
    h = 8*R//3+80
    precision = h+48
    k = 3*R+3
    assert R % 3 == 0 and LAST < 1 << 29
    assert 3*h <= 9*R and 2*h <= 6*R
    assert h < precision < k
    assert 8*R+239 < 3*h and 5*R+153 < 2*h
    assert 6072399*(8*R+237) < 28*(1 << 47)
    assert h-3+47 < precision-2
    chunks = (precision-2+CHUNK-1)//CHUNK
    degree = chunks*((1 << CHUNK)-1)
    assert degree < 1 << 62
    print("Full h, precision, k, chunks, seed bytes, degree",
          h, precision, k, chunks, chunks*(BITS//8), degree)


def data(r, v, pieces):
    """Verify the supplied small-instance components and the exact prime flag."""
    n = value(v << r)
    components = Counter(pieces)
    remainder, extra = divmod(n, prod(pieces))
    assert extra == 0 and fmpz(remainder).is_prime()
    components[remainder] += 1
    assert all(fmpz(p).is_prime() and p % 48 in (1, 7) for p in components)
    assert prod(p**e for p, e in components.items()) == n
    prime = bool(fmpz(n).is_prime())
    assert prime == (sum(components.values()) == 1)
    return components, prime


def controls():
    """Five labels obey the analytic divisor-gap proof, plus repeated-factor cases."""
    r, h = 93, 278
    table = {}
    for v, pieces in [(277, [6151]), (375, []), (907, [193, 1879]), (921, []), (1075, [])]:
        t = v << r
        n = value(t)
        cutoff = 1 << h
        assert valuation(n-1) == 3*r+3
        assert 4*n < cutoff**3 and 2*h <= 6*r
        assert -(cutoff**2)//2 < -96*t**5+58*t**4-8*t**3 < 0
        table[v] = data(r, v, pieces)
    assert [v for v in table if table[v][1]] == [375, 921, 1075]
    yield table, h, 282

    r = 3
    table = {v: data(r, v, pieces) for v, pieces in
             [(25, [103]), (81, [103, 241, 9463]), (165, []), (14459, [97, 97, 4999])]}
    assert table[25][0][103] == table[81][0][103] == 1
    assert table[14459][0][97] == 2
    yield table, 8, 12


def divisors(primes):
    """One term per positive divisor, including when factors are repeated."""
    values = [1]
    for p, e in primes.items():
        values = [x*p**j for x in values for j in range(e+1)]
    assert len(set(values)) == len(values) == prod(e+1 for e in primes.values())
    return values


def residue(d, precision):
    """The unique representative congruent to one modulo four, rescaled."""
    r = (d if d % 4 == 1 else -d) % (1 << precision)
    return (r-1)//4


def exponent(index, precision):
    """For small controls only, find the base-five index by elementary lifting."""
    target = 4*index+1
    modulus = 1 << precision
    a, now, step = 0, 1, 5
    for j in range(precision-2):
        if (target-now) % (1 << (j+3)):
            now = now*step % modulus
            a += 1 << j
        step = step*step % modulus
    assert now == target
    return a


def order(support, bits):
    """Exact u-order of the sum of (1+u)^a for a in the supplied support."""
    if not support:
        return 1 << bits
    value = 0
    for j in range(bits-1, -1, -1):
        low = {a for a in support if a < 1 << j}
        high = {a-(1 << j) for a in support if a >= 1 << j}
        if low == high:
            value += 1 << j
            support = high
        else:
            support = low ^ high
    assert support == {0}
    return value


def fingerprint(indices, seed):
    """Evaluate the 128-bit query directly over all divisor positions."""
    result = FIELD.zero()
    for i in indices:
        term = FIELD.one()
        for point in seed:
            i, digit = divmod(i, 1 << CHUNK)
            term *= point**digit
        assert i == 0
        result += term
    return result


def batches(table, h, precision):
    rng = Random(764+precision)
    seed = [FIELD([rng.getrandbits(1) for _ in range(BITS)])
            for _ in range((precision-2+CHUNK-1)//CHUNK)]
    maximum = 1 << (precision-2)
    checked = prime_cases = visits = largest = 0
    for length in range(len(table)+1):
        for labels in combinations(table, length):
            prime_present = any(table[v][1] for v in labels)
            components = sum((table[v][0] for v in labels), Counter())
            predicted = 0
            for p, e in components.items():
                rho = max(valuation(p-1), valuation(p+1))
                assert rho < h or (rho >= precision and e == 1)
                predicted += ((1 << valuation(e+1))-1) << (rho-2)
            if not prime_present:
                assert predicted < maximum
                largest = max(largest, predicted)

            indices = [residue(d, precision) for d in divisors(components)]
            parity = {i for i, count in Counter(indices).items() if count % 2}
            support = {exponent(i, precision) for i in parity}
            actual = order(support, precision-2)
            assert actual == min(predicted, maximum)
            assert (not parity) == prime_present
            assert fingerprint(indices, seed).is_zero() == prime_present
            visits += len(indices)
            prime_cases += int(prime_present)
            checked += 1
    print("Precision, subsets, containing a prime, divisor visits, largest finite order",
          precision, checked, prime_cases, visits, largest)


def main():
    start = process_time()
    ctx.threads = 1
    bounds()
    for args in controls():
        batches(*args)
    print("CPU seconds", round(process_time()-start, 3))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
