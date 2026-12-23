"""Verify limits on auxiliary-field sign tests and divisibility queries on the walk."""
from fractions import Fraction
from itertools import combinations
from math import factorial, gcd, isqrt, lcm, prod

from flint import arb, ctx

from grid_radial_common_density import BATCHES, N
from grid_radial_forecast import END
from grid_radial_order_tree import BITS, LEAVES
from grid_radial_walk import HALF
from grid_radial_walk_budget import DROP, MIN_BITS, PAIR_BITS, SPAN, STEP_BITS, capacity
from grid_strip_holdout import small_primes
from proth_interval_budget import mertens


FIELD_BITS = 128
ROLL_BITS = 1_000_000
PRIMORIAL_BITS = 144_251_803  # Verified in grid_radial_forecast.py
LEVEL = 1024
SIEVE_BITS = 37_400_000


def fraction_bounds():
    """Exceptional smooth part, progression length and no-hit expansion."""
    two = arb(2)
    height = two**FIELD_BITS
    assert BATCHES == 62 and HALF.bit_length() == 94_026 and END == 100_000_000
    assert MIN_BITS-DROP > ROLL_BITS+FIELD_BITS
    assert mertens(height, 1) < 160 and mertens(END, -1) > 32
    assert two.sqrt()/(1-two.sqrt()/2) < 5
    large_part = 2*two**(-arb(ROLL_BITS)/256)*arb(160)**(5*BATCHES)
    assert large_part < two**-1635
    period = PRIMORIAL_BITS + HALF.bit_length() + 2*ROLL_BITS
    hidden = SPAN-DROP-period
    assert period == 146_345_829 and hidden == 74_994_001
    assert STEP_BITS + 36 + period < N and SIEVE_BITS < N
    # Upper bound on the reciprocal sum over the no-hit primes.
    assert BATCHES*arb(160//32).log() < 100 and 2*BATCHES < END
    density = arb(-200).exp()
    main_tail = arb(100)**LEVEL/factorial(LEVEL)
    endpoints = two**(1+(FIELD_BITS+6)*LEVEL-hidden)
    assert density > two**-289 and main_tail < two**-1965
    assert endpoints*two**(2*SIEVE_BITS) < two**-56_000
    # Summing over all squarefree Selberg weight pairs uses at most
    # three nonempty choices for each prime dividing their lcm.
    pair_cost = mertens(two**SIEVE_BITS, 1)**6
    assert pair_cost < two**153
    error = main_tail*pair_cost + endpoints*two**(2*SIEVE_BITS)
    assert error < density*two**-1500
    outside = ((density+main_tail)/height+endpoints)/(density-main_tail-endpoints)
    assert outside < two**-127
    print("Period bits, hidden bits, log2 positive-part exception", period, hidden,
          large_part.log()/two.log())
    print("Density lower, log2 sieve error relative, outside query bound", density,
          (error/density).log()/two.log(), outside)
    return large_part, outside


def selection(large_part, outside):
    """Include each global loss once, even for an adaptive proposal list."""
    two = arb(2)
    assert 1+35+8 == 44 and 2*STEP_BITS+1 < N
    # Stride and 61 possible coincidences with the selected prime residue.
    bits = BATCHES*(N+44)
    cutoff = 2**34
    ratio = mertens(cutoff, 1)*(arb(bits)/(34*(cutoff-1))).exp()
    assert ratio < arb("43.497")
    relative = two**-1500
    rho = (ratio/(SIEVE_BITS*two.log())+relative)/(1-relative)
    assert rho < arb("0.000001677871")
    unit_loss = BATCHES*LEAVES*two**(1-BITS)
    loss = large_part + BATCHES*two**(-DROP) + two**80*outside
    assert unit_loss < two**-487 and loss < two**-47
    minimum = ((1-unit_loss)/2-loss)/rho
    assert 297996 < minimum < 297997
    print("Euler factor, single proposal bound, minimum proposals", ratio, rho, minimum.ceil())
    for depth, cap, percent in ((N-64, 734, "0.123156"), (STEP_BITS-66, 2222, "0.372823")):
        assert capacity(depth, PAIR_BITS) == cap
        annual = (loss + two**-262 + cap*rho)/(1-unit_loss)
        assert 100*annual < arb(percent)
        print("Dense lcm proposals, annual upper percent", cap, 100*annual)


def field_control():
    """Compare the auxiliary sign and the proposed divisibility oracle."""
    checked = fires = 0
    for p in small_primes(103):
        if p == 2:
            continue
        for b in range(1, p):
            order = next(i for i in range(1, p) if pow(b, i, p) == 1)
            for r, c in ((3, 5), (5, 21), (7, 6), (11, 2)):
                divisors = [order//gcd(order, c*t) for t in (1, 2, r, 2*r)]
                for k in range(1, 38):
                    x = pow(b, c*k, p)
                    y = pow(x, r, p)
                    a, a2, z, z2 = (k % d == 0 for d in divisors)
                    assert (x == 1, x == p-1, y == 1, y == p-1) == (a, a2 and not a, z, z2 and not z)
                    passed = (y == 1 and x != 1) or (y == p-1 and x != p-1)
                    assert passed == (z2 and not a2)
                    checked += 1
                    fires += passed
    assert fires > 0
    print("Auxiliary sign checks, noncancelled tests", checked, fires)


def local_control():
    """Exhaust the no-hit CRT model and Selberg quadratic form on a tiny walk."""
    # Repeated start classes and a prime at which the selected root is forbidden.
    shifts = (0, 2, 7, 11)
    slope = 3
    primes = (5, 7, 11, 13)
    banned = {p: {(-s) % p for s in shifts} for p in primes}
    safe = [p for p in primes if all((1-slope*s) % p != 0 for s in shifts)]
    assert len(safe) < len(primes) and min(map(len, banned.values())) < len(shifts)
    period = prod(primes)
    kept = [1+slope*t for t in range(period)
            if all(t % p not in banned[p] for p in primes)]
    assert len(kept) == prod(p-len(banned[p]) for p in primes)
    local = {p: Fraction(1, p-len(banned[p])) for p in safe}
    divisors = {prod(a): a for j in range(len(safe)+1) for a in combinations(safe, j)}
    alpha = {d: prod((local[p] for p in a), start=Fraction(1)) for d, a in divisors.items()}
    for d, weight in alpha.items():
        assert sum(n % d == 0 for n in kept) == weight*len(kept)
    h = {d: prod((local[p]/(1-local[p]) for p in a), start=Fraction(1))
         for d, a in divisors.items()}
    cutoff = isqrt(period)
    indices = [d for d in divisors if d <= cutoff]
    total = sum(h[d] for d in indices)
    weights = {}
    for d in indices:
        sign = (-1)**len(divisors[d])
        tail = sum(h[j] for j in indices if d*j <= cutoff and gcd(j, d) == 1)
        weights[d] = sign*h[d]*tail/(alpha[d]*total)
    assert weights[1] == 1 and max(map(abs, weights.values())) == 1
    quadratic = sum(weights[d]*weights[e]*alpha[lcm(d, e)] for d in indices for e in indices)
    direct = sum(sum(weights[d] for d in indices if n % d == 0)**2 for n in kept)
    assert quadratic == 1/total == direct/len(kept)
    print("Toy period, allowed starts, usable primes, Selberg mean", period, len(kept), safe, quadratic)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 160
    ctx.threads = 1
    field_control()
    local_control()
    selection(*fraction_bounds())
