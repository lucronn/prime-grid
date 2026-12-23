"""Equal first-order product data with and without a proved prime on one wheel."""
from hashlib import sha256
from itertools import combinations
from math import gcd, isqrt, lcm, prod
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_eisenstein_angles import parameters
from grid_eisenstein_monomial import four
from grid_eisenstein_probe import reduced_denominator
from grid_eisenstein_validate import SOURCE, WITNESS_DIGEST
from grid_eisenstein_wheel import M, build


def trial_prime(n):
    """Used only for the primes through 499 and the known part of p-1."""
    return n > 1 and all(n % d for d in range(2, isqrt(n)+1))


def prove_prime(p, known):
    """Check a one-base Pocklington certificate, including all known factors."""
    assert known**2 > p and (p-1) % known == 0
    assert pow(2, p-1, p) == 1
    rest = known
    for q in range(2, 500):
        if rest % q:
            continue
        assert trial_prime(q)
        assert gcd(pow(2, (p-1)//q, p)-1, p) == 1
        while rest % q == 0:
            rest //= q
    assert rest == 1


def count_pairs(weights, prime_index):
    """Enumerate all equal-cardinality, equal-mass pairs of subsets."""
    total = changed = 0
    for size in range(len(weights)+1):
        groups = {}
        for indices in combinations(range(len(weights)), size):
            mass = sum(weights[i] for i in indices)
            counts = groups.setdefault(mass, [0, 0])
            hit = prime_index in indices
            total += sum(counts)
            changed += counts[1-hit]
            counts[hit] += 1
    return total, changed


def grid(split):
    return [pt for r, s in combinations(split, 2) for pt in four(r, s)]


def audit(split, positions, a_lcm, probes, m, prime_position, groups):
    """Fix one multiplier, independently classify all labels, and evaluate both triples."""
    assert all(trial_prime(p) and p % 3 == 1 for p in split+probes)
    assert min(probes) > 2*max(split) and len(set(probes)) == len(probes)
    j = prod(split)
    wheel = prod(probes)
    k = a_lcm**2 * wheel
    u = 3**m
    assert u > 4*k*k+1 and gcd(k, 6) == gcd(a_lcm, wheel) == 1
    z = u*k
    t = z*(z+1)
    step = t//j
    exponent = a_lcm**2*t//3
    assert t == step*j and step % (u*wheel) == 0
    weights = [a*a*(j//d) for a, b, d in positions]
    labels = [1+step*w for w in weights]
    for (a, b, d), n in zip(positions, labels):
        assert a*a+3*b*b == 4*d and a % 2 == b % 2 == 1
        assert a_lcm % a == a_lcm % d == j % d == 0
        assert (n-1)*d == t*a*a
        assert exponent == (n-1)//3 * d*(a_lcm//a)**2
        assert d*(a_lcm//a)**2 % 3 == 1
    hit = positions.index(prime_position)
    prime = labels[hit]
    a, b, d = prime_position
    prove_prime(prime, z*a*a//d)
    for i, n in enumerate(labels):
        if i != hit:
            assert pow(2, n-1, n) != 1
        assert bool(fmpz(n).is_prime()) == (i == hit)
    counts = count_pairs(weights, hit)
    print("A, F, m, J, prime and bits", a_lcm, wheel, m, j, prime_position, prime.bit_length())
    print("Equal-size equal-mass pairs, differing decisions", *counts)
    assert hit in groups[0] and hit not in groups[1]
    assert [positions[i][2] for i in groups[0]] == [positions[i][2] for i in groups[1]]
    products, coefficients = [], []
    for indices in groups:
        values = [weights[i] for i in indices]
        mass = sum(values)
        second = sum(x*y for x, y in combinations(values, 2))
        third = prod(values)
        coefficients.append((mass, second, third))
        product = prod(labels[i] for i in indices)
        products.append(product)
        assert product == 1 + step*(mass+step*(second+step*third))
        power = pow(2, exponent, product)
        raw, reduced = reduced_denominator(power, product)
        selected = gcd(product, power*power+power+1)
        assert selected == gcd(product, raw) == (prime if hit in indices else 1)
        assert product % step**2 == 1+mass*step
        assert raw % step**2 == 1
        assert reduced % step**2 == (2-selected) % step**2
        for q in probes:
            assert (reduced % (q*q) != 1) == (hit in indices)
        print("Coordinates", [positions[i] for i in indices])
        print("Coefficients", coefficients[-1])
        print("L, B*, D modulo F²", product % wheel**2, raw % wheel**2, reduced % wheel**2)
    assert coefficients[0][0] == coefficients[1][0]
    assert (products[0]-products[1]) % step**2 == 0
    return counts, coefficients, products, step


def full_prefix(samples, coeff):
    """Check survival and product prefixes without assuming any full-scale hit."""
    records = np.memmap(SOURCE, mode="r", dtype="<u4").reshape(-1, 3)
    assert sha256(records).hexdigest() == WITNESS_DIGEST
    for a, b, d in samples:
        assert not np.any((records[:, 0] == a) & (records[:, 1] == b))
    a_lcm = parameters()[0]
    factor = build()[0]
    k = int(a_lcm*a_lcm*factor)
    assert k % 1_000_000_007 == 249_542_350
    width = 1 << 20
    bits = 996_578_523
    with ctx.workprec(width+120):
        z = arb(k)*arb(3)**M
        step = z*(z+1)/670561
        prefixes = []
        for first, second, third in coeff:
            product = 1 + step*(first+step*(second+step*third))
            prefix = (product / arb(2)**(bits-width)).floor().unique_fmpz()
            assert prefix is not None and prefix.bit_length() == width
            prefixes.append(prefix)
        assert prefixes[0] == prefixes[1] and prefixes[0] % 1_000_000_007 == 522_556_376
    print("Full-size survivors, product bits, matching prefix bits", len(samples), bits, width)


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions to check the certificate")
    ctx.threads = 1
    start = process_time()

    small = [7, 13, 19]
    probes = [p for p in range(39, 80) if p % 3 == 1 and trial_prime(p)]
    a_lcm = lcm(*(n for n in range(1, 39) if gcd(n, 6) == 1))
    small_grid = grid(small)
    small_groups = ((0, 7, 10), (1, 6, 11))
    counts, coeff, _, _ = audit(small, small_grid, a_lcm, probes, 147,
                                 (23, 1, 133), small_groups)
    assert counts == (240, 220) and coeff[0][0] == 12_783

    # This restricted grid uses only the divisibility conditions needed
    # by the twelve positions. The leading coefficient now agrees too.
    split = [31, 97, 223]
    positions = grid(split)
    probes = [p for p in range(447, 500) if p % 3 == 1 and trial_prime(p)]
    a_lcm = lcm(prod(split), *(a for a, b, d in positions))
    groups = ((1, 5, 8), (0, 6, 9))
    counts, coeff, products, step = audit(split, positions, a_lcm, probes, 349,
                                          (65, 51, 3007), groups)
    assert counts == (64, 64)
    assert coeff[0][2] == coeff[1][2] == 48_722_893_879_542_025
    first, second = products
    assert first-second == 60_521_852_160 * step**2
    assert first.bit_length() == second.bit_length() == 4488
    equal_bits = first.bit_length() - (first^second).bit_length()
    assert equal_bits == 1496
    print("Product bits, matching leading bits", first.bit_length(), equal_bits)
    samples = [small_grid[i] for group in small_groups for i in group]
    samples.extend(positions[i] for group in groups for i in group)
    full_prefix(samples, coeff)
    print("CPU seconds", process_time()-start)


if __name__ == "__main__":
    main()
