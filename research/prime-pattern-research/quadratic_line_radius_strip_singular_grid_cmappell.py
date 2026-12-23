"""Check the witness at five by norms, modular sections and binary power sums."""

from collections import Counter
from itertools import combinations
from math import isqrt

from quadratic_line_radius_strip_singular_grid_alltheta import field_rows, moments
from quadratic_line_radius_strip_singular_grid_blocktheta import POLYNOMIALS


def odd_squares(limit):
    return [i*i for i in range(1, isqrt(limit)+1, 2)]


def coefficients(limit):
    """Divide both numerators by the triangular series using formal division."""
    first = sum(1 << j for j in odd_squares(limit))
    fifth = sum(1 << (5*j) for j in odd_squares(limit//5))
    denominator = sum(1 << (j*(j+1)//2) for j in range(isqrt(2*limit)+1))

    def divide(word):
        for i in range(limit+1):
            if word >> i & 1:
                word ^= (denominator ^ 1) << i
        return word & ((1 << (limit+1))-1)

    return divide(first), divide(fifth)


def odd_divisor_parity(n):
    return sum(n % j == 0 for j in range(1, isqrt(n)+1, 2)) & 1


def norms(low, high, first, fifth):
    stats = Counter()
    squares = odd_squares(16*high)
    values = set(squares)
    for j in range(low, high+1):
        n = 8*j-1
        raw = odd_divisor_parity(n)
        reduced = n
        while reduced % 5 == 0:
            reduced //= 5
        selected = reduced % 5 in (2, 3)
        result = selected and odd_divisor_parity(reduced)
        direct = sum(2*n-5*y in values for y in squares if 5*y < 2*n) % 2
        assert result == direct == ((first ^ fifth) >> j & 1)
        stats["labels"] += 1
        stats["ramified"] += reduced != n
        stats["ignored ramification"] += result != (raw and n % 5 in (2, 3))
        if reduced == n:
            stats["nonresidues"] += selected
            stats["all ones"] += result
            stats["raw mark mismatch"] += result != raw
            stats["single term mismatch"] += (fifth >> j & 1) != result
    print("Norm window", low, high, dict(stats))
    assert stats["ignored ramification"] and stats["raw mark mismatch"]


def fib(j):
    a, b = 0, 1
    for _ in range(j):
        a, b = b, a+b
    return a


def power_sum(i, period):
    # If i has low weight, only binomial terms of valuation one can contribute.
    terms = 0
    units = 0
    for j in range((-10*i) % period, 2*i+1, period):
        order = j.bit_count()+(2*i-j).bit_count()-i.bit_count()
        if order == 1:
            terms += 1
        elif order == 0:
            units += 1
    assert units == 0
    return terms


def full_power(i, period, factorials):
    """Evaluate a full binomial row modulo four using odd factorial parts."""
    total = 0
    for j in range((-10*i) % period, 2*i+1, period):
        order = j.bit_count()+(2*i-j).bit_count()-i.bit_count()
        if order < 2:
            total += (factorials[2*i]*factorials[j]*factorials[2*i-j] << order)
    assert total % 2 == 0
    return total//2 % 2


def trace_fibers(n):
    q = 1 << n
    traces = field_rows(n, Counter())
    modulus = POLYNOMIALS[n]

    def mul(a, b):
        result = 0
        while b:
            if b & 1:
                result ^= a
            a <<= 1
            if a & q:
                a ^= modulus
            b >>= 1
        return result

    def fifth(a):
        square = mul(a, a)
        return mul(mul(square, square), a)

    cubic = [mul(mul(b, b), b) for b in range(q)]
    field = dict(zip(cubic[1:], traces))
    fibers = Counter(mul(fifth(h), h ^ 1) for h in range(q))
    segre = Counter(fifth(mul(fifth(w), w) ^ w) for w in range(q))
    assert fibers == segre and set(fibers.values()) == {2} and fibers[0] == 2
    for a, trace in field.items():
        assert fibers[a] == 2*((4*q-trace*trace) % 5 in (1, 4))

    if n <= 9:
        factorials = [1]
        for j in range(1, 2*q):
            factorials.append(factorials[-1]*(j//(j & -j)) % 4)
        sums = [0]*q
        for a in fibers:
            value = 1
            for i in range(1, q-1):
                value = mul(value, a)
                sums[i] ^= value
        for i in range(1, q-1):
            assert sums[i] == full_power(i, q-1, factorials)
            if i.bit_count() <= n//2:
                assert sums[i] == power_sum(i, q-1) % 2
    return Counter(trace for a, trace in field.items() if a not in fibers)


def parent_checks(n, first, fifth):
    q = 1 << n
    k = n//2
    traces = trace_fibers(n) if n <= 11 else None
    stats = Counter()
    expected = Counter()
    measured = Counter()
    values = []
    bound = isqrt(4*q-1)
    for x in range(-bound, bound+1):
        if x % 4 != 1:
            continue
        label = 4*q-x*x
        raw = odd_divisor_parity(label)
        mark = raw and label % 5 in (2, 3)
        i = (label+1)//8
        assert ((first ^ fifth) >> i & 1) == mark
        assert (first >> i & 1) == (raw and x % 8 == 5)
        if traces is not None:
            assert traces[x] % 2 == mark
        if mark:
            values.append((q+x-1)//4)
        stats["traces"] += 1
        stats["ones"] += mark
        stats["wrong on 5 mod 8"] += x % 8 == 5 and (fifth >> i & 1) != mark
        if x % 8 != 1:
            continue
        stats["1 mod 8"] += 1
        stats["covered multiples of three"] += x % 3 == 0 and mark
        for h in range(1, n-1):
            address = h, x % (4 << h)
            expected[address] ^= mark
            measured[address] ^= fifth >> i & 1
    assert expected == measured
    stats["parents"] += len(expected)
    stats["odd parents"] += sum(expected.values())
    term = moments(values, k+1)
    assert term == (fib(k-1) % 2 << k)
    stats["failed universal one"] += term == 0
    print("Height", n, "leading coefficient", term >> k, dict(stats))
    return stats


def tilings(n):
    k = n//2
    total = 0
    for bits in combinations(range(n), k):
        i = sum(1 << j for j in bits)
        total += power_sum(i, (1 << n)-1)
    assert total == n*fib(k-1), (n, total, n*fib(k-1))
    return total


if __name__ == "__main__":
    first, fifth = coefficients(1 << 14)
    norms(1, 1024, first, fifth)
    norms(1025, 4096, first, fifth)
    counts = sum((parent_checks(n, first, fifth) for n in range(3, 16, 2)), Counter())
    print("All heights", dict(counts))
    assert counts["failed universal one"] and counts["wrong on 5 mod 8"]
    print("Carries", [tilings(n) for n in range(3, 20, 2)])
    print("Target k modulo three", 166_096_422 % 3)
