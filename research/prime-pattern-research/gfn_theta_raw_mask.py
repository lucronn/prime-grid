"""Exact mask tests and cost thresholds for aggregate shift-48 queries."""

from fractions import Fraction as F
from functools import cache
from math import gcd, isqrt

from flint import arb, ctx, fmpz, fmpz_mod_poly_ctx, fq_default_ctx

from gfn_single_tag import element, word


RAW = 147862208
FROZEN = 6151504
MINIMUM = F(".500087571661")
EXECUTION = F(".0040042001")
SAMPLING = F("1e-12")
SQUARE = F("1.919270195e-11")
YEAR = 31557600
RESERVES = (F("5190747.013"), F("5481887.418"))
FLOORS = (F(".650847264181342"), F(".647153921898836"))


def multiplication(b):
    q = 1 << b
    modulus = q+3
    z = fmpz_mod_poly_ctx(2).gen()
    field = fq_default_ctx(modulus=z**b+z+1, var="z")
    elements = [element(field, i) for i in range(q)]
    table = []
    for x in range(q):
        row = [0]
        for y in range(1, q):
            doubled = row[y//2] << 1
            value = doubled ^ (modulus if doubled >= q else 0) ^ (x if y % 2 else 0)
            assert value == word(elements[x]*elements[y])
            row.append(value)
        table.append(row)
    return table


def linear_masks(weights, q):
    for projection in range(1, q):
        yield sum(((w & projection).bit_count() % 2) << j for j, w in enumerate(weights))


def descend(support, mask, n):
    lo = depth = 0
    hi = n
    while hi-lo > 1:
        mid = (lo+hi)//2
        left = ((1 << mid)-1) ^ ((1 << lo)-1)
        if (support & mask & left).bit_count() % 2:
            hi = mid
        else:
            lo = mid
        depth += 1
    return lo, depth


def root_tests(n, masks):
    successes = []
    paths = wrong = 0
    for support in range(1, 1 << n):
        good = 0
        for mask in masks:
            if (support & mask).bit_count() % 2:
                index, depth = descend(support, mask, n)
                assert support & mask & (1 << index) and depth <= (n-1).bit_length()
                mistaken, _ = descend(support, (1 << n)-1, n)
                wrong += not (support & (1 << mistaken))
                paths += 1
                good += 1
        successes.append(F(good, len(masks)))
    assert wrong and min(successes) > 0
    print("Size, masks, odd paths, unweighted failures, minimum",
          n, len(masks), paths, wrong, min(successes))
    return min(successes)


def finite_controls():
    table = multiplication(3)
    masks = []
    for beta in range(8):
        weights = [1]
        for _ in range(7):
            weights.append(table[beta][weights[-1]])
        masks.extend([0, *linear_masks(weights, 8)])
    assert root_tests(8, masks) == F(1, 16)
    table = multiplication(4)
    basis = [1, 2, 4, 8]
    pairs = [(1, y) for y in range(16)]+[(0, 1)]
    masks = []
    for x, y in pairs:
        weights = [table[c][bit] for c in (x, y) for bit in basis]
        masks.extend(linear_masks(weights, 16))
    assert root_tests(8, masks) == F(16, 17)*F(8, 15)
    # Each of the three four-position blocks represents one arbitrary
    # field element. Sweep all pairs of variable assignments, then count
    # the eight nonzero projections that preserve each nonzero result.
    zeros = [0]*4096
    for a, b in pairs:
        for c, d in pairs:
            x, y, z = table[table[a][c]], table[table[b][c]], table[table[a][d]]
            for i, u in enumerate(x):
                for j, v in enumerate(y):
                    offset = i+16*j
                    for k, w in enumerate(z):
                        if u ^ v ^ w == 0:
                            zeros[offset+256*k] += 1
    assert zeros[0] == 289 and max(zeros[1:]) == 289-256
    assert zeros[1] == max(zeros[1:])
    print("Two-axis nonempty supports, maximum failures, sharp", len(zeros)-1,
          max(zeros[1:]), zeros[1:].count(33))
    crop_tests = 0
    for n in range(2, 17):
        for length in range(1, n+1):
            for index in range(n):
                count = sum((index-start) % n < length for start in range(n))
                assert count == length
                crop_tests += n
    print("Cyclic singleton checks", crop_tests)


def actual_controls():
    table = multiplication(3)
    for exponent, n in ((4, 8), (8, 3)):
        support = terms = primes = 0
        for i in range(n):
            d = 6*(i//2)+(1 if i % 2 == 0 else 5)
            x = (2*d)**(exponent//2)
            target = x*x+1
            count = sum(isqrt(target-j*j)**2 == target-j*j for j in range(2, x+1, 2))
            assert 2*count == fmpz(target).divisor_sigma(0)
            prime = int(fmpz(target).is_prime())
            assert not prime or count == 1
            assert (pow(3, (target-1)//2, target) == target-1) or not prime
            support += (count % 2) << i
            terms += count
            primes += prime
        assert support
        checks = 0
        for beta in range(8):
            weights = [1]
            while len(weights) < n:
                weights.append(table[beta][weights[-1]])
            for mask in linear_masks(weights, 8):
                if (support & mask).bit_count() % 2:
                    j, _ = descend(support, mask, n)
                    assert support & (1 << j)
                    checks += 1
        print("Exponent, terms, primes, raw support and odd paths",
              exponent, terms, primes, bin(support), checks)


def sizes():
    lower, upper = 2468413344, 2911999968
    assert not lower % 6 and not upper % 6 and 3*RAW == upper-lower
    for d in (lower+1, upper-1):
        scaled = arb(d << 48).log()*(1 << 22)
        digits = int((scaled/arb(10).log()).floor().unique_fmpz())+1
        bits = int((scaled/arb(2).log()).floor().unique_fmpz())+1
        assert digits >= 100000000 and bits <= 333192839
        assert gcd(d, 6) == 1 and d < 1 << 48
        print("D, digits, bits", d, digits, bits)
    order = (1 << 32)-1
    factors = [3, 5, 17, 257, 65537]
    divisors = [1]
    for p in factors:
        assert fmpz(p).is_prime()
        divisors += [p*d for d in divisors]
    assert max(divisors) == order
    high = sum(int(fmpz(d).euler_phi()) for d in divisors if d > RAW)
    assert sum(int(fmpz(d).euler_phi()) for d in divisors) == order
    print("Field points with order above raw interval length", high)
    for count, weight in ((RAW, RAW+1488), (FROZEN, FROZEN)):
        for domain in ((1 << 32), high):
            for probes in (2, 3):
                detection = (1-F(count-1, domain))*(1-F(1, 1 << probes))
                scores = price(weight, detection)
                assert (scores[-1] >= MINIMUM) == (probes == 3)
                print("Shared geometric point, size, domain, probes and floors",
                      count, domain, probes, *(round(float(s), 12) for s in scores))


def price(weight, detection):
    return tuple((gross-weight*SQUARE)*detection-EXECUTION-SAMPLING for gross in FLOORS)


@cache
def chance(length, bits):
    if not bits:
        return (1-F(length-1, 1 << 32))/2
    q = 1 << bits
    axes = max(0, (length-1).bit_length()-2)
    return F(q, q+1)**axes*F(q, 2*q-2)


def schedule(size, bits, limit, prefixes):
    miss = F(1)
    visited = worst = 0
    depth = (size-1).bit_length()
    weight = size+1488 if size == RAW else size
    for j in range(1, min(32, limit)+1):
        left = limit-j
        length = min(size, 1 << left)
        if prefixes:
            fixed = max(0, depth-left)
            fraction = F(1, 1 << fixed)
        else:
            fraction = F(length, size)
        miss *= 1-fraction*chance(length, bits)
        visited += length
        # Query the smaller half. The longer residual path visits at most
        # length-1 extra positions since every read eliminates that many.
        worst = max(worst, visited+length-1)
        scores = price(weight, 1-miss)
        if scores[-1] >= MINIMUM:
            return j, worst, scores
    return None


def thresholds():
    for bits in range(4, 11):
        single = chance(RAW, bits)
        roots = next(j for j in range(1, 33) if price(RAW+1488, 1-(1-single)**j)[1] >= MINIMUM)
        if bits in (6, 7):
            assert roots == (4 if bits == 6 else 3)
        scores = price(RAW+1488, 1-(1-single)**roots)
        print("Full tensor b, single, roots, quotas and .99 floor",
              bits, round(float(single), 9), roots, roots+28, round(float(scores[-1]), 12))
    for size in (RAW, FROZEN):
        for prefixes in (False, True):
            for bits in (0, 6, 7, 8, 10):
                for limit in range(20, 37):
                    result = schedule(size, bits, limit, prefixes)
                    if result:
                        break
                assert result
                roots, visits, scores = result
                days = [(YEAR-fee-60)/(limit*86400) for fee in RESERVES]
                print("Size, prefix, b, calls, roots, visits, scores and days/call",
                      size, prefixes, bits, limit, roots, visits,
                      *(round(float(x), 10) for x in (*scores, *days)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable controls")
    with ctx.workprec(160):
        finite_controls()
        actual_controls()
        sizes()
        thresholds()
