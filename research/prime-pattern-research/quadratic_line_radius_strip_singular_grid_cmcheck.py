"""Trace-class responses from reduced CM polynomials and affine field counts."""

from collections import Counter, defaultdict
from functools import cache
from math import isqrt
from time import process_time

from flint import fmpz, fmpz_poly, nmod_poly

from quadratic_line_radius_strip_singular_grid_alltheta import field_rows
from quadratic_line_radius_strip_singular_grid_blocktheta import POLYNOMIALS


LIMIT = 31
MASK = (1 << (LIMIT+1))-1
ODD = sum(1 << i for i in range(1, LIMIT+1, 2))


def multiply(p, q):
    """Binary polynomial multiplication with bit i representing T^i."""
    result = 0
    while p:
        bit = p & -p
        result ^= q << (bit.bit_length()-1)
        p ^= bit
    return result


def powers(polynomial):
    """Formal division of T P' by P truncated after degree LIMIT."""
    assert polynomial & 1
    divisor = polynomial & MASK
    result = dividend = divisor & ODD
    # At step i the low i bits are the quotient, the high bits the remainder.
    for i in range(1, LIMIT+1):
        if result >> i & 1:
            result ^= (divisor ^ 1) << i
    result &= MASK
    assert multiply(result, divisor) & MASK == dividend
    return result


def powers_by_product(polynomial):
    """Invert a binary unit by successive Frobenius powers."""
    value = polynomial & ODD
    factor = polynomial & MASK
    for _ in range(LIMIT.bit_length()):
        value = multiply(value, factor) & MASK
        factor = multiply(factor, factor) & MASK
    return value


@cache
def hilbert(label):
    polynomial = fmpz_poly.hilbert_class_poly(-label)
    bits = sum((int(c) & 1) << i for i, c in enumerate(polynomial))
    assert bits & 1 and bits.bit_length() == polynomial.degree()+1
    return bits


def trace_polynomial(label, stats):
    full = low = 1
    additive = 0
    for g in range(1, isqrt(label)+1, 2):
        if label % (g*g):
            continue
        factor = hilbert(label//(g*g))
        full = multiply(full, factor)
        low = multiply(low, factor & MASK) & MASK
        additive ^= powers(factor)
        stats["contents"] += 1
    assert low == full & MASK
    assert additive == powers(low) == powers_by_product(low)
    return full, additive


def field_class(n):
    """The existing affine code indexes by b, while a=b^3 is the reciprocal j."""
    q = 1 << n
    modulus = POLYNOMIALS[n]
    defining = nmod_poly([(modulus >> j) & 1 for j in range(n+1)], 2)
    assert defining.factor()[1] == [(defining, 1)]

    def mul(a, b):
        value = 0
        while b:
            if b & 1:
                value ^= a
            b >>= 1
            a <<= 1
            if a & q:
                a ^= modulus
        return value

    classes = defaultdict(list)
    for b, x in enumerate(field_rows(n, Counter()), 1):
        classes[x].append(mul(b, mul(b, b)))
    assert len({a for row in classes.values() for a in row}) == q-1
    return classes, mul


def direct(parameters, mul):
    """Compute every power and the full product, grouping by Frobenius orbits."""
    unseen = set(parameters)
    totals = [0]*(LIMIT+1)
    product = 1
    while unseen:
        first = min(unseen)
        a = first
        orbit = [1]
        while a in unseen:
            unseen.remove(a)
            orbit = orbit + [0]
            for i in range(len(orbit)-1, 0, -1):
                orbit[i] ^= mul(a, orbit[i-1])
            a = mul(a, a)
        assert a == first and set(orbit) <= {0, 1}
        product = multiply(product, sum(c << i for i, c in enumerate(orbit)))
        power = 1
        for i in range(1, LIMIT+1):
            power = mul(power, first)
            a = power
            for _ in range(len(orbit)-1):
                totals[i] ^= a
                a = mul(a, a)
            assert a == power
    assert set(totals) <= {0, 1}
    return product, sum(c << i for i, c in enumerate(totals))


def check(n):
    stats = Counter()
    start = process_time()
    classes, mul = field_class(n)
    bound = isqrt(4 << n)
    assert set(classes) == {x for x in range(-bound, bound+1) if x % 4 == 1}
    parents = defaultdict(int)
    projected = defaultdict(lambda: 1)
    cm_time = 0.
    for x, params in classes.items():
        label = (4 << n)-x*x
        tick = process_time()
        poly, word = trace_polynomial(label, stats)
        cm_time += process_time()-tick
        assert (poly, word) == direct(params, mul)
        assert len(params) == poly.bit_length()-1
        prime = bool(fmpz(label).is_prime())
        marked = len(params) % 2
        assert not prime or marked
        assert (word >> 1 & 1) == marked*((x-1)//4 % 2)
        reverse = int(bin(poly)[2:][::-1], 2)
        primitive = powers(hilbert(label))
        stats["labels"] += 1
        stats["negative"] += x < 0
        stats["primes"] += prime
        stats["ordinary impostors"] += marked and not prime
        stats["multiple contents"] += poly != hilbert(label)
        stats["reversed errors"] += powers(reverse) != word
        stats["primitive errors"] += primitive != word
        stats["even classes"] += not marked
        stats["even nonzero"] += not marked and word != 0
        for r in range(n-1):
            key = r, x % (4 << r)
            parents[key] ^= word
            projected[key] = multiply(projected[key], poly & MASK) & MASK

    for key, expected in parents.items():
        assert powers(projected[key]) == expected
        stats["parents"] += 1
        stats["one parents"] += key[1] == 1
        stats["one nonzero"] += key[1] == 1 and expected != 0
        if key[0] and key[1] == 1:
            assert expected & 2 == 0
    print(n, dict(stats), "CM seconds %.6f, total %.6f" % (cm_time, process_time()-start))
    return stats


if __name__ == "__main__":
    result = sum((check(n) for n in (3, 5, 7, 9, 11)), Counter())
    for key in ("reversed errors", "primitive errors", "even nonzero"):
        assert result[key]
    print("All checks", dict(result), "distinct class polynomials", hilbert.cache_info().misses)
    POLYNOMIALS[13] = (1 << 13)+(1 << 4)+(1 << 3)+3
    check(13)
