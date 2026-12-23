"""Test q = 2*p*k + 1 for all k dividing lcm(1,...,B) above a trial-factor floor."""

from bisect import bisect_right
from math import gcd, isqrt, lcm, prod
from time import monotonic
import json


def primes_through(limit):
    return [n for n in range(2, limit + 1) if all(n % i for i in range(2, isqrt(n) + 1))]


def divisor_lists(bound):
    left, right = [1], [1]
    divisor_count = 1
    for prime in primes_through(bound):
        powers = [1]
        while powers[-1] * prime <= bound:
            powers.append(powers[-1] * prime)
        divisor_count *= len(powers)
        if len(left) <= len(right):
            left = [k * s for k in left for s in powers]
        else:
            right = [k * s for k in right for s in powers]
    assert len(left) * len(right) == divisor_count
    assert max(left) * max(right) == lcm(*range(1, bound + 1))
    return left, sorted(right)


def screen(p, bound, floor):
    if p < 3 or not p % 2 or any(p % t == 0 for t in range(3, isqrt(p) + 1, 2)):
        raise ValueError('an odd prime exponent is required')
    left, right = divisor_lists(bound)
    small_primes = primes_through(127)
    sieve = prod(small_primes)
    stride = 2 * p
    first_k = (floor - 1) // stride + 1
    tested = above_floor = eligible = next_bit = 0
    hits = []
    reciprocal_sum = 0.0
    for a in left:
        start = bisect_right(right, (first_k - 1) // a)
        above_floor += len(right) - start
        for b in right[start:]:
            k = a * b
            q = stride * k + 1
            if q <= 2 * floor:
                next_bit += 1
            if q % 8 not in (1, 7):
                continue
            eligible += 1
            if gcd(q, sieve) != 1 and q not in small_primes:
                continue
            tested += 1
            reciprocal_sum += 1 / k
            if pow(2, p, q) == 1:
                hits.append(q)
    return {'exponent': p, 'bound': bound, 'floor_exclusive': floor,
            'max_q': stride * max(left) * right[-1] + 1,
            'divisors_of_lcm': len(left) * len(right), 'above_floor': above_floor,
            'in_first_bit_above_floor': next_bit, 'eligible_mod_8': eligible,
            'modular_powers': tested, 'sum_reciprocal_k_over_tested': reciprocal_sum,
            'divisors_found': sorted(hits)}


if __name__ == '__main__':
    # Check the full divisor enumeration and both inclusive/exclusive boundaries.
    for b in (7, 12, 17):
        left, right = divisor_lists(b)
        total = lcm(*range(1, b + 1))
        divisors = {k for i in range(1, isqrt(total) + 1) if total % i == 0
                    for k in (i, total // i)}
        assert sorted(a * c for a in left for c in right) == sorted(divisors)
    assert screen(11, 4, 0)['divisors_found'] == [23, 89]
    assert screen(11, 4, 23)['divisors_found'] == [89]
    assert screen(11, 4, 89)['divisors_found'] == []
    assert {233, 1103, 2089} <= set(screen(29, 19, 0)['divisors_found'])
    t0 = monotonic()
    result = screen(344700023, 64, 1 << 76)
    result['elapsed_seconds'] = monotonic() - t0
    print(json.dumps(result, indent=2))
