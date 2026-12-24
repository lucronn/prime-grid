"""Supply ceilings for an exact deterministic smooth-twist row bound."""

from bisect import bisect_right
from collections import Counter
from functools import cache
from itertools import combinations
from math import gcd, isqrt, log2, prod

from gfn_discovery_twist_capacity import (
    CAP, FIELDS, HIGH, LOW, MAX_SUPPORT, MIN_LENGTH, SUPPORTS, WORDS,
    above_power, compatible_product, count,
)
from structure import primes_through, strong_prime_check


GUARDS = ((64, 15), (704, 225))  # Q times this ratio must cover the row weight.
BASE_BITS = (HIGH + (1 << 19) - 1) >> 19
THRESHOLD = 60
DIVISORS = primes_through(isqrt(CAP))
SIEVE = prod(primes_through(113))


def check_row(r, h, exponents, extra, d):
    """Align a signed row by pairing indices, then multiply its unsigned terms."""
    m = r * h
    row = 0 if h == 1 else r
    factors = tuple(zip((2, 3, 5), exponents))
    radical = prod(p for p, e in factors if e % r)
    weights = [d**(i * extra) * prod(p**((i*e*extra + r-1)//r) for p, e in factors)
               for i in range(m + 1)]
    radices = [b // a for a, b in zip(weights, weights[1:])]
    assert min(radices) > 16 * (m * radical + 2)
    assert prod(radices) == weights[m]
    digits = [v // 2 for v in radices]
    for i in range(m):
        j = (row - i) % m
        if i < j and i + j >= m:
            digits[j] *= -1
    terms = []
    total = wrong_sign = wrong_weight = 0
    for i in range(m):
        j = (row - i) % m
        wrap = i + j >= m
        factor, rem = divmod(weights[i]*weights[j], weights[row]*weights[m]**wrap)
        assert not rem and factor > 0
        terms.append(radices[i]*radices[j]*factor)
        pair = digits[i]*digits[j]
        signed = -pair if wrap else pair
        assert signed > 0
        total += signed*factor
        wrong_sign += pair*factor
        wrong_weight += signed
    target = weights[m]**2 * prod(p**(h*(r-gcd(e, r))) for p, e in factors)
    assert prod(terms) == target
    assert (64*total)**m >= (15*m)**m * target
    assert total != wrong_sign and (total != wrong_weight) == (radical > 1)
    return radical > 1


def row_controls():
    rows = changed = 0
    for r in (3, 5, 7, 9, 15, 21):
        exponents = ((1,), (r,), (2, 3), (r, 1), (3, 5, 7), (1, r+1, r-1))
        for h in (1, 2, 4):
            for powers in exponents:
                for extra in (1, 2):
                    for d in (2**32, 2**32 + 1):
                        changed += check_row(r, h, powers, extra, d)
                        rows += 1
    print("Aligned rows, changed by missing factor", rows, changed)


def small_guard(m, product, radical, guard):
    """Use the cube of the D^(2/3) test."""
    a, b = guard
    return above_power((a*product)**3, (b*m)**3 * radical**2, 6*LOW, m)


def small_orders():
    bounds = {guard: Counter() for guard in GUARDS}
    checked = 0
    for r in range(1, BASE_BITS + 1, 2):
        for s in range(WORDS.bit_length()):
            m = r << s
            f = min(FIELDS, (WORDS - 1) // m)
            if m < MIN_LENGTH or not f:
                continue
            if not small_guard(m, CAP**f, 1 if r == 1 else 2, GUARDS[0]):
                continue
            assert r > 13
            checked += 1
            product = compatible_product(r, s, f, DIVISORS)
            for guard, orders in bounds.items():
                radical = 2
                while small_guard(m, product, radical, guard):
                    orders[r] = max(orders[r], radical)
                    radical += 1
                assert radical <= MAX_SUPPORT + 1
    print("Small-order banks", checked, bounds)
    return bounds


def descending_bank(m, f, verify):
    """Take the largest f survivors of the small-prime filter or prime test."""
    h = m & -m
    r = m // h
    first = 1 + 2*h*((-2*pow(2*h, -1, r)) % r)
    assert first >= r - 1 > 113
    top = CAP - (CAP - first) % (2*m)
    assert top % (2*h) == 1 and top % r == r-1
    product = 1
    for q in range(top, 0, -2*m):
        if gcd(q, SIEVE) != 1 or (verify and not strong_prime_check(q)):
            continue
        product *= q
        f -= 1
        if not f:
            break
    return product


def large_lengths():
    """Visit each m at its largest legal field count. Stop on a monotone failure."""
    for f in range(1, FIELDS + 1):
        largest = (WORDS - 1) // f
        smallest = MIN_LENGTH if f == FIELDS else (WORDS - 1) // (f + 1) + 1
        upper = 64 * CAP**f
        for m in range(largest, smallest - 1, -1):
            # For r>636 the loss 2^(636/r) is less than two.
            if 2 * upper <= 15 * m * THRESHOLD << (2 * LOW // m):
                break
            h = m & -m
            if m // h <= BASE_BITS:
                continue
            exponent = 2 * LOW - BASE_BITS * h
            assert exponent > 0 and f == min(FIELDS, (WORDS - 1) // m)
            # Square to lose at most half a bit before inspecting the bank.
            if upper**2 > (15 * m * THRESHOLD)**2 << (2 * exponent // m):
                yield m, f, exponent


def large_orders():
    banks = []
    sieved = tested = 0
    for m, f, exponent in large_lengths():
        sieved += 1
        potential = descending_bank(m, f, False)
        if 64 * potential <= 15 * m * THRESHOLD << (exponent // m):
            continue
        tested += 1
        product = descending_bank(m, f, True)
        if not above_power(64 * product, 15 * m * THRESHOLD, exponent, m):
            continue
        h = m & -m
        assert product == compatible_product(m // h, h.bit_length() - 1, f, DIVISORS)
        banks.append((m, product, exponent))
    print("Large orders sieved, tested, rechecked", sieved, tested, len(banks))
    best = {}
    for a, b in GUARDS:
        # Estimate just the overall maximum. Certify the ceiling on every bank.
        ratio, length, winner, power = max(
            (2**(log2(a*q) - log2(b*m) - e/m), m, q, e) for m, q, e in banks)
        top = int(ratio)
        assert top >= THRESHOLD and above_power(a*winner, b*length*top, power, length)
        for m, q, e in banks:
            assert not above_power(a*q, b*m*(top+1), e, m)
        best[a, b] = (top, length)
    print("Support ceilings and lengths", best)
    return best


@cache
def powers(prime, bits):
    result = []
    value = prime
    while value <= 1 << bits:
        result.append(value)
        value *= prime
    return result


def odd_parts(limit, bits):
    """Count odd parts up to 2^bits with twice their radical at most limit."""
    assert 2 <= limit < 2*3*5*7
    primes = primes_through(limit // 2)[1:]
    counts = [1, sum(len(powers(p, bits)) for p in primes), 0]
    for p, q in combinations(primes, 2):
        if 2*p*q <= limit:
            counts[2] += sum(bisect_right(powers(q, bits), (1 << bits) // x)
                             for x in powers(p, bits))
    return counts


def count_control(limit):
    """Exhaust the odd parts and all even bases in two small strips."""
    counts = [0, 0, 0]
    divisors = primes_through(63)
    for odd in range(1, 4096, 2):
        primes = [p for p in divisors if odd % p == 0]
        rest = odd
        for p in primes:
            while rest % p == 0:
                rest //= p
        if rest > 1:
            primes.append(rest)
        if 2 * prod(primes) > limit:
            continue
        counts[len(primes)] += 1
        for low in (20, 23):
            occupied = sum(1 for i in range(1, 13) if 1 << low < (odd << i)**2 < 1 << 24)
            assert occupied <= (24 - low + 1) // 2
    assert counts == odd_parts(limit, 12)
    print("Exhaustive odd parts", limit, counts)


def capacity(orders, limit):
    assert limit >= MAX_SUPPORT
    count_control(limit)
    by_k = {}
    for k in range(19, HIGH.bit_length()):
        bits = (HIGH + (1 << k) - 1) >> k
        width = (HIGH - LOW + (1 << k) - 1) >> k
        pooled = width * sum(odd_parts(limit, bits))
        integral = sum(count(s, [r], k) - count(s, [], k)
                       for r, cap in orders.items() for s in SUPPORTS if prod(s) <= cap)
        by_k[k] = (pooled, integral)
    totals = [sum(column) for column in zip(*by_k.values())]
    print("Pooled, integral, all, k>=20", *totals, sum(totals), sum(totals) - sum(by_k[19]))
    assert sum(totals) < min(1_548_532, 1_582_313)


def main():
    assert BASE_BITS == 636
    assert WORDS < LOW and not small_guard(MIN_LENGTH, CAP**FIELDS, 1, GUARDS[0])
    row_controls()
    small = small_orders()
    large = large_orders()
    for guard in GUARDS:
        capacity(small[guard], large[guard][0])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    main()
