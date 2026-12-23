"""Adaptive parity with repeated output labels and a refined global supply floor."""

from fractions import Fraction as Q
from itertools import product
from math import comb, factorial, isqrt
from time import process_time

import numpy as np
from flint import arb, ctx

from quadratic_line_cells import progression_mass
from quadratic_line_deep import LOWER, MASS, CLASSES
from quadratic_line_masks import parity
from quadratic_line_rank import ball
from quadratic_line_supply import errors
from quadratic_line_visible import partial, prefix
from quadratic_line_window import GCD_CLASSES, RAW, WINDOW, powers
from structure import primes_through

LEAVES = 2**22
ORDERS = (15, 14, 13, 10, 9, 6)


def even(length, p):
    return (1+(1-2*p)**length)/2


def failure(n, p):
    if not p:
        return Q(1)
    return (1-p)*(1-(1-2*p)**n)/(2*n*p)


def penalty(n, p):
    return (1-(n-1)*(p/(1-p))**2)/(1-p)


def controls():
    checks = 0
    for n in (2, 4, 8, 16):
        m = n//2
        for p in (Q(0), Q(1, 10*n), Q(1, 2*n), Q(4, 5*n)):
            z = 1-p
            assert failure(n, p) == even(m, p)*failure(m, p)
            g = penalty(n, p)
            for r, s in product(range(m+1), repeat=2):
                for d in range(m-max(r, s)+1):
                    for b in range(m-s-d+1):
                        first = z**(m-r)*(1-even(b, p))
                        second = z**(d+b)*even(m-r-d, p)*failure(m, p)
                        second *= penalty(m, p)**(s+d+b)
                        target = failure(n, p)*g**(r+s+d)
                        assert target <= 1 and first+second >= target
                        checks += 1
    print("Subtree coefficient controls", checks)


def best_outputs():
    # Optimize the output of each leaf independently for each adaptive mask triple.
    cases = ((0, 1), (1, 8), (1, 5), (1, 2), (4, 5))
    weights = [[a**x.bit_count()*(b-a)**(4-x.bit_count()) for x in range(16)]
               for a, b in cases]
    best = [0]*len(cases)
    trees = 0
    for root, left, right in product(range(16), repeat=3):
        groups = [[] for _ in range(4)]
        for flags in range(16):
            high = parity(root & flags)
            low = parity((right if high else left) & flags)
            groups[2*high+low].append(flags)
        for j, mass in enumerate(weights):
            total = 0
            for outputs in groups:
                total += max(sum(mass[x] for x in outputs if x & bit) for bit in (1, 2, 4, 8))
            best[j] = max(best[j], total)
        trees += 1
    for score, (a, b) in zip(best, cases):
        optimum = Q(score, b**4)
        plan = 1-failure(4, Q(a, b))
        if 2*a <= b:
            assert optimum == plan
        else:
            assert optimum > plan
        print("Four-label prior, maximum and geometric", a, b, optimum, plan)
    print("Mask trees with output optimization", trees)


def primes_seven(start, end):
    """Yield primes in the extra class-seven octaves, using bounded segments."""
    lo, hi = 2**start, 2**end
    assert lo > isqrt(hi) and start >= 4
    sievers = [(p, pow(16, -1, p)) for p in primes_through(isqrt(hi))[1:]]
    for base in range(lo, hi, 2**24):
        candidates = np.ones((min(base+2**24, hi)-base)//16, dtype=bool)
        for p, inv in sievers:
            candidates[-(base+7)*inv % p::p] = False
        yield base+7+16*np.flatnonzero(candidates)


def census(end):
    expected = [p for p in primes_through(2**16) if p > 2**9 and p % 16 == 7]
    assert list(np.concatenate(list(primes_seven(9, 16)))) == expected
    count = 0
    divisors = []
    for ps in primes_seven(26, end):
        values = powers(ps)
        indices = (2*(values+1)**2-1) % ps == 0
        divisors.extend(map(int, ps[indices]))
        count += len(ps)
    print("Class seven, upper bit, primes, divisors of D", end, count, divisors)
    return sum((Q(1, p) for p in divisors), Q())


def lower_error():
    _, lo, hi, count = prefix()
    outer = MASS-lo
    loss = Q(".206")*outer**len(ORDERS)/factorial(len(ORDERS))
    cost = 0
    for j, d in enumerate(ORDERS):
        loss += outer**j*hi**(d+1)/(factorial(j)*factorial(d+1))
        cost += comb(CLASSES, j)*errors(count, d)
    for s, t in product(range(33), repeat=2):
        value = sum((-1)**j*comb(t, j)*partial(s, d) for j, d in enumerate(ORDERS))
        assert value <= int(s+t == 0)
    print("Lower polynomial error, endpoint bits and loss", float(loss), cost.bit_length(),
          float(Q(cost, RAW)))
    return ball(loss+Q(cost, RAW))


def supply(last, extra, loss):
    mass, count = progression_mass(last, 30)
    charge = mass+(166_096_418//last-count)/2**30
    tail = ball(Q(".28792")+extra+Q(GCD_CLASSES, 2**36))+charge
    log_loss = tail*2**26/(2**26-4)
    product_floor = arb(".12651")/arb("1.038448")*(-log_loss).exp()
    print("Last census bit, class seven mass, log loss, lower fraction",
          last, float(charge), float(log_loss), float(product_floor-loss))
    return product_floor-loss


def application(estimate, mean, distance):
    # Check the rational conditions for all smaller trees using four equal packets.
    peak = Q(4, 5*LEAVES)
    assert (LEAVES-1)*peak <= (1-peak)**2
    assert (1-LEAVES*peak/4)**4 > LEAVES*peak/(2*(1-peak)**2)
    p = ball(mean)/(WINDOW*estimate)
    empty = (1-p)*(1-(1-2*p)**LEAVES)/(2*LEAVES*p)
    outside = mean*WINDOW/(distance**2*RAW)
    print("Prior mean, padded mean, geometric success, band risk, applicable",
          float(mean), float(LEAVES*p), float(1-empty), float(outside),
          LEAVES*p < ball(Q(4, 5)))
    return LEAVES*p < ball(Q(4, 5)) and 2*empty > 1+ball(outside)


if __name__ == "__main__":
    ctx.prec = 112
    ctx.threads = 1
    start = process_time()
    assert application(ball(LOWER), Q("1.111"), Q(".001"))
    loss = lower_error()
    for bits in (27, 28):
        trial = supply(bits, Q(), loss)
        if application(trial, Q("1.149"), Q(".0001")):
            break
    else:
        raise AssertionError("No census can clear the threshold in this range")
    observed = census(bits)
    actual = supply(bits, observed, loss)
    assert actual > arb(".09034256")
    assert application(actual, Q("1.111"), Q(".001"))
    assert application(actual, Q("1.149"), Q(".0001"))
    controls()
    best_outputs()
    print("CPU excluding imports", process_time()-start)

