"""Factor-blind interval and fractional tests with blocked polynomial products."""

from fractions import Fraction
from itertools import combinations
from math import comb, gcd, isqrt, lcm, prod
from time import perf_counter

from flint import ctx, fmpz, fmpz_mod_poly_ctx

from proth_shared import root_product


def interval(lo, hi, modulus, *, derivative=False):
    """Return T(0) and optionally T'(0) for T(z)=prod(r+z, lo<r<=hi)."""
    length = hi-lo
    assert length > 0 and modulus > 1
    width = isqrt(length-1)+1
    count = length//width
    block = root_product(fmpz_mod_poly_ctx(modulus), range(-width, 0))
    starts = [lo+i*width for i in range(count)]
    values = block.multipoint_evaluate(starts)
    if derivative:
        slopes = block.derivative().multipoint_evaluate(starts)

    value, slope = 1, 0
    for i, term in enumerate(values):
        v = int(term)
        if derivative:
            slope = (slope*v + value*int(slopes[i])) % modulus
        value = value*v % modulus
    for r in range(lo+count*width+1, hi+1):
        if derivative:
            slope = (slope*r + value) % modulus
        value = value*r % modulus
    return value, slope


def crossing(product, lo, hi):
    if product == 1:
        return 1
    value, _ = interval(lo, hi, product)
    return gcd(product, value)


def lifted_phase(g, lo, hi, scale):
    """Use the crossing gcd g from this interval. Prime multiplicities are allowed."""
    if g == 1:
        return Fraction()
    power = g**(hi//lo-1)  # Endpoints are powers of two.
    value, slope = interval(lo, hi, g*power, derivative=True)
    divisor = gcd(value, power)
    assert (g*slope) % divisor == 0
    residue = scale * (g*slope//divisor) * pow(value//divisor, -1, g)
    return Fraction(residue % g, g)


def split_phase(g, lo, hi, scale):
    """Recover the phase with lifts only to squares of squarefree divisors."""
    limit = hi//lo-1
    weight = sum(scale//j for j in range(1, limit+1))
    phase = Fraction()
    remaining = g
    for j in range(limit, 0, -1):
        if remaining == 1:
            break
        left, right = hi//(j+1), hi//j
        part = crossing(remaining, left, right)
        if part > 1:
            value, slope = interval(left, right, part*part, derivative=True)
            assert value % part == 0 and gcd(value//part, part) == 1
            residue = weight * slope * pow(value//part, -1, part)
            phase += Fraction(residue % part, part)
            # Every p in this part has multiplicity at most j in g.
            remaining //= gcd(remaining, pow(part, j, remaining))
        weight -= scale//j
    assert remaining == 1
    return phase % 1


def restrict(phase, child_product):
    """Project the reduced parent fraction to a product of whole child labels."""
    u, v = phase.as_integer_ratio()
    divisor = gcd(v, child_product)
    if divisor == 1:
        return Fraction()
    residue = (u * pow(v//divisor, -1, divisor)) % divisor
    return Fraction(residue, divisor)


def reference(labels, lo, hi, scale):
    """Independent check by factoring the small labels and summing rational terms."""
    factors = {}
    for label in labels:
        for prime, exponent in fmpz(label).factor():
            p = int(prime)
            assert p > lo and p not in factors
            factors[p] = exponent
    g = prod(p**min(e, hi//p) for p, e in factors.items())
    total = sum((Fraction(scale, i*p)
                 for p in factors for i in range(1, hi//p+1)), Fraction())
    return g, total


def controls():
    # Point differences can be nonunits. Include tails and exact-square lengths.
    ring_checks = 0
    for modulus in (9, 15, 77, 13**3):
        for length in range(1, 80):
            terms = range(8, 8+length)
            value = prod(terms)
            slope = sum(value//r for r in terms)
            assert interval(7, 7+length, modulus, derivative=True) == (
                value % modulus, slope % modulus)
            ring_checks += 1

    cases = hits = repeated = bounded = children = 0
    for a, gap in ((4, 1), (3, 2), (4, 3), (5, 2), (5, 4), (7, 2)):
        lo, hi = 1 << a, 1 << (a+gap)
        scale = lcm(*range(1, hi//lo))
        primes = [p for p in range(lo+1, hi+50) if fmpz(p).is_prime()]
        inside = [p for p in primes if p < hi]
        labels = [inside[0]**3, inside[1], inside[-1]*primes[-1], primes[-2]**2]
        factorial = prod(range(lo+1, hi+1))
        for size in range(len(labels)+1):
            for group in combinations(labels, size):
                product = prod(group)
                g = crossing(product, lo, hi)
                target_g, target = reference(group, lo, hi, scale)
                assert g == gcd(product, factorial) == target_g
                phase = lifted_phase(g, lo, hi, scale)
                assert phase == split_phase(g, lo, hi, scale) == target % 1
                if product > 1:
                    square = product*product
                    direct = Fraction(-scale*(comb(square-1, hi)-1), square)
                    assert phase == direct % 1
                    cases += 1
                    hits += g > 1
                    repeated += g % (inside[0]**2) == 0
                    if target <= Fraction(1, 4):
                        assert bool(phase) == (g > 1)
                        bounded += 1
                for k in range(size+1):
                    for child in combinations(group, k):
                        _, expected = reference(child, lo, hi, scale)
                        assert restrict(phase, prod(child)) == expected % 1
                        children += 1
    print("ring checks, binomials, hits, repeated gcd factor, bounded, child checks",
          ring_checks, cases, hits, repeated, bounded, children)


def benchmark(m, a, gap, positions):
    # Reduced instances of 1+2^m(2+3t), selected to exercise each multiplicity.
    labels = [1+((2+3*t) << m) for t in positions]
    product = prod(labels)
    lo, hi = 1 << a, 1 << (a+gap)
    scale = lcm(*range(1, hi//lo))
    start = perf_counter()
    g = crossing(product, lo, hi)
    first = perf_counter()
    phase = lifted_phase(g, lo, hi, scale)
    second = perf_counter()
    split = split_phase(g, lo, hi, scale)
    third = perf_counter()
    target_g, target = reference(labels, lo, hi, scale)
    assert g == target_g and phase == split == target
    assert 0 < phase <= Fraction(1, 4)
    assert phase.denominator == g
    assert {hi//int(p) for p, _ in fmpz(g).factor()} == set(range(1, hi//lo))
    for label in labels:
        _, expected = reference([label], lo, hi, scale)
        assert restrict(phase, label) == expected
        assert bool(expected) == (gcd(g, label) > 1)
    width = isqrt(hi-lo-1)+1
    print("m, a, d, labels, length, width, blocks, tail", m, a, gap, len(labels),
          hi-lo, width, *divmod(hi-lo, width))
    print("P bits, gcd bits, lift bits, hits, hit primes", product.bit_length(),
          g.bit_length(), (g**(hi//lo)).bit_length(),
          sum(gcd(g, n) > 1 for n in labels), len(fmpz(g).factor()))
    print("seconds for crossing, lift, split", first-start, second-first, third-second)
    if hi-lo < 100_000:
        start = perf_counter()
        value = 1
        for r in range(lo+1, hi+1):
            value = value*r % product
        assert gcd(value, product) == g
        print("seconds for serial Python crossing", perf_counter()-start)


if __name__ == "__main__":
    ctx.threads = 1
    controls()
    benchmark(35, 14, 2, [4, 31, 9, 60])
    benchmark(55, 18, 3, [1, 59, 64, 493, 218, 294, 280, 113])
