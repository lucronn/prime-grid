"""Finite reciprocal-mass bounds for individual and arbitrary order windows."""

from functools import cache
from fractions import Fraction as Q
from math import factorial, prod

from eta import BOUND, SUPPLY
from probe import check_constants, inverse_product
from structure import primes_through


ODD = primes_through(59)[1:]
SCALE = 10**15


@cache
def fifth_root_upper(num, den):
    """The smallest multiple of 1/SCALE above or equal to (num/den)^(1/5)."""
    left, right = 0, SCALE
    target = num*SCALE**5
    assert 0 <= num <= den
    while right-left > 1:
        mid = (left+right)//2
        if den*mid**5 < target:
            left = mid
        else:
            right = mid
    return Q(right, SCALE)


@cache
def odd_factor(p, exponent):
    if exponent == 0:
        return Q(1)
    return odd_factor(p, exponent-1)+fifth_root_upper((p-1)**2, p**(exponent+2))


@cache
def even_factor(exponent, odd_allowed):
    if exponent == 0:
        return fifth_root_upper(1, 4**3) if odd_allowed else Q(0)
    spacing = 1 if exponent == 2 else 2
    term = fifth_root_upper(1, 2**(exponent+2)*spacing**3)
    return even_factor(exponent-1, odd_allowed)+term


def odd_patterns(limit, max_power, i=0):
    """Initial odd primes with nonincreasing positive valuations."""
    yield 1, 1, Q(1)
    prime = ODD[i]
    for e in range(1, max_power+1):
        pe = prime**e
        if pe > limit:
            break
        for value, tau, weight in odd_patterns(limit//pe, e, i+1):
            yield value*pe, tau*(e+1), weight*odd_factor(prime, e)


def envelope(bits):
    # Compare every pattern via upper rounding after the rearrangement of exact weights.
    assert prod(ODD) > 2**bits
    base = fifth_root_upper(1, (28*BOUND)**2)
    error = Q(29, 14*BOUND)
    best = {True: (Q(0), 0, 0), False: (Q(0), 0, 0)}
    count = 0
    for l in range(bits+1):
        for odd, tau, weight in odd_patterns(2**(bits-l), bits-l):
            count += 1
            for all_orders in (False, True):
                levels = l+int(all_orders)
                score = tau*levels*error+weight*even_factor(l, all_orders)*base
                best[all_orders] = max(best[all_orders], (score, odd, l))
    print("endpoint bits, patterns", bits, count)
    for all_orders, (score, odd, length) in best.items():
        print("including odd orders" if all_orders else "window", "a, L, E, mass, model lift",
              odd, length, odd << length, float(score), float(1/(1-score)))
    return best


def all_exponents(bits):
    # All prime divisors of prod_{j<=T}(2^j-1), with T=2^bits.
    # Condition on avoiding primes <= B. Reuse the verified TF26 upper density.
    t = 2**bits
    options = []
    for depth in range(max(84, 2*bits-12), max(84, 2*bits)+10):
        tail = Q(t*(t+1), 2*depth*2**depth)
        if tail >= 1:
            continue
        euler = Q(1, 16)*inverse_product(depth)
        # -log(1-1/p) <= 1/(p-1), or use a union bound on product loss.
        lift = euler/(1-tail)
        options.append((lift, depth, tail, euler))
    lift, depth, tail, euler = min(options)
    print("all orders up to 2^b, b, depth, tail, intermediate product, model lift",
          bits, depth, float(tail), float(euler), float(lift))
    return lift


def inequalities():
    check_constants()
    assert BOUND == 2**28
    # log(1+x) <= x^(2/5), after writing y = log(1+x).
    e = sum(Q(1, factorial(i)) for i in range(9))
    assert e**2*Q(25, 24)**2 > 8
    assert e**3*Q(7, 6)**2 > 27
    # Cyclotomic product and maximum gain for the audited mask.
    assert Q(1, 2)*Q(3, 4)*(1-Q(1, 4)) > Q(1, 4)
    assert Q(SUPPLY, SUPPLY-(SUPPLY-1)//4) < Q(4, 3)


if __name__ == "__main__":
    inequalities()
    for budget in (32, 40, 48, 52):
        result = envelope(budget)
        assert result[True][0] < Q(8, 100)
    assert all_exponents(52) < Q(42, 10)
    assert all_exponents(62) < 5

