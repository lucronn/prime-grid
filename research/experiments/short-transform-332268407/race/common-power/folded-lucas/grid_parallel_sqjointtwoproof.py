"""Paired circle statistics, isolated rational poles and a fixed-radius obstruction."""
from math import gcd, isqrt, prod
from time import process_time

import numpy as np
from flint import arb, ctx, fmpq, fmpz, nmod_poly

from grid_parallel_sqjointtoruslift import multiply
from principal_factorial_screen import remainder_tree

RADIUS = 2*17**5
GENERATORS = ((3, 2), (1, 6), (5, 6), (3, 8), (9, 4), (3, 10), (11, 6),
              (9, 10), (7, 12), (15, 2), (15, 4), (9, 14), (13, 12))


def rational_sum(terms):
    values = [fmpq(int(weight), int(n)) for weight, n in terms if weight]
    while len(values) > 1:
        if len(values) % 2:
            values.append(fmpq(0))
        values = [a+b for a, b in zip(values[::2], values[1::2], strict=True)]
    return values[0]


def orientations(limit):
    table = {}
    for x in range(1, isqrt(limit)+1, 2):
        if x % 3 == 0:
            continue
        for y in range(4, isqrt(limit-x*x)+1, 4):
            if y % 3:
                pair = (x, y if x*y % 3 == 1 else -y)
                table.setdefault(x*x+y*y, []).append(pair)
    return table


def power(z, exponent):
    result = (1, 0)
    for _ in range(exponent):
        result = multiply(result, z)
    return result


def angles():
    table = orientations(100_000)
    products = {}
    references = {}
    for n, points in table.items():
        value = (1, 0)
        for point in points:
            value = multiply(value, point)
        products[n] = value
        references[n] = [point for point in points if gcd(*point) == 1]

    checked = primes = power_cases = 0
    for total in range(34, 100_000, 48*53):
        for n in range(17, total//2+1, 24):
            m = total-n
            if gcd(n, m) > 1 or not references.get(n) or not references.get(m):
                continue
            grouped = multiply(power(products[n], len(table[m])),
                               power(products[m], len(table[n])))
            prime_pair = bool(fmpz(n).is_prime() and fmpz(m).is_prime())
            for first in references[n]:
                for second in references[m]:
                    u, v = multiply(first, second)
                    assert (grouped[0]*v == grouped[1]*u) == prime_pair
                    power_cases += fmpz(n).is_perfect_power() or fmpz(m).is_perfect_power()
                    checked += 1
                    primes += prime_pair
    assert (checked, primes, power_cases) == (31590, 3792, 36)
    print("Angle comparisons, prime pairs, including a proper power", checked, primes, power_cases)


def direct_coefficients(total, height):
    length = (total-34)//24+1
    counts = np.zeros(length, dtype=np.int64)
    weights = np.zeros(length, dtype=np.int64)
    ys = np.arange(4, isqrt(total)+1, 4, dtype=np.int64)
    squares = ys[ys % 3 != 0]**2
    for x in range(1, isqrt(total-17)+1, 2):
        if x % 3 == 0:
            continue
        indices = (x*x+squares[squares <= total-17-x*x]-17)//24
        counts[indices] += 1
        weights[indices] += height+x
    return counts, weights


def theta_product(total, height):
    modulus = 2**61-1
    length = (total-34)//24+1
    odd = [0]*length
    even = [0]*length
    for x in range(1, isqrt(total-33)+1, 2):
        if x % 3:
            odd[(x*x-1)//24] = height+x
    for y in range(4, isqrt(total-18)+1, 4):
        if y % 3:
            even[(y*y-16)//24] = 1
    coefficients = nmod_poly(odd, modulus)*nmod_poly(even, modulus)
    return np.array(coefficients.coeffs()[:length], dtype=np.int64)


def poles():
    total = RADIUS
    assert total >= 2**21 and total % 48 == 34
    height = isqrt(total)+1
    start = process_time()
    counts = theta_product(total, 1)
    weights = theta_product(total, height)
    counts = (weights-counts)//(height-1)
    norms = np.arange(17, total, 24, dtype=np.int64)
    combined = counts*weights[::-1]
    generated = process_time()
    value = rational_sum(zip(combined, norms, strict=True))
    built = process_time()
    primes = [p for p in range(17, total, 24) if 25*p > total and fmpz(p).is_prime()]
    selected = process_time()
    numerators = remainder_tree(primes, value.p).tolist()
    denominators = remainder_tree([p*p for p in primes], value.q).tolist()
    observed = []
    poles_seen = singletons = 0
    for p, numerator, denominator in zip(primes, numerators, denominators, strict=True):
        expected = int(weights[(total-p-17)//24])
        if denominator % p:
            assert expected == 0
            continue
        poles_seen += 1
        residue = numerator*pow(denominator//p, -1, p) % p
        assert 0 < residue < p and residue == expected
        if height < residue < 2*height:
            singletons += 1
            if gcd(residue-height, total-p) == 1:
                observed.append(p)
    decoded = process_time()
    direct = [p for p in primes if fmpz(total-p).is_prime()]
    elapsed = process_time()-decoded
    assert observed == direct
    assert (len(primes), poles_seen, singletons, len(observed)) == (24432, 12401, 5290, 4922)
    assert (value.p.bit_length(), value.q.bit_length()) == (372960, 372949)
    first, second = direct_coefficients(total, height)
    assert np.array_equal(first, counts) and np.array_equal(second, weights)
    print("Total, n slots, nonzero terms, numerator and denominator bits",
          total, len(norms), np.count_nonzero(combined), value.p.bit_length(), value.q.bit_length())
    print("Primes, poles, singletons, prime pairs, first and last",
          len(primes), poles_seen, singletons, len(observed), observed[0], observed[-1])
    print("CPU theta, rational, prime inputs, decode, direct complements",
          generated-start, built-generated, selected-built, decoded-selected, elapsed)


def shell_positions(generators):
    points = [(1, 0)]
    for x, y in generators:
        a, b = x*x-y*y, 2*x*y
        choices = ((a, b), (x*x+y*y, 0), (a, -b))
        points = [multiply(z, w) for z in points for w in choices]
    result = [(j, v) if v > 0 else (-j, -v) for v, j in points]
    assert len(set(j for j, v in result)) == 3**len(generators)
    return sorted(result)


def shell_controls():
    labels = shared = recovered = true_pairs = angle_checks = 0
    for size in (2, 3, 4):
        points = shell_positions(GENERATORS[:size])
        gaps = [prod(abs(j-k)//12 for k, w in points if j != k) for j, v in points]
        for a in (5, 8, 11, 13):
            scale = 35 << a
            norms = [(1-scale*j)**2+(scale*v)**2 for j, v in points]
            assert len({n+m for n, m in zip(norms, reversed(norms), strict=True)}) == 1
            counts = [prod(e+1 for q, e in fmpz(n).factor() if q % 4 == 1)//2 for n in norms]
            weights = [c*d for c, d in zip(counts, reversed(counts), strict=True)]
            value = rational_sum(zip(weights, norms, strict=True))
            all_norms = prod(norms)
            angle_bound = 1
            for index, ((j, v), n, gaps_here, weight) in enumerate(
                    zip(points, norms, gaps, weights, strict=True)):
                m = norms[-1-index]
                exposed = n//gcd(n, gaps_here)
                fraction = n*value
                assert exposed > weight and gcd(int(fraction.q), exposed) == 1
                observed = int(fraction.p % exposed)*pow(int(fraction.q % exposed), -1, exposed) % exposed
                assert observed == weight
                assert value.q % (exposed//gcd(weight, exposed)) == 0
                common = gcd(1-scale*j, v)
                angle_bound *= exposed//gcd(exposed, common**2)
                primitive = common == gcd(1+scale*j, v) == 1
                good = primitive and observed == 1
                assert good == bool(fmpz(n).is_prime() and fmpz(m).is_prime())
                labels += 1
                shared += gcd(n, all_norms//n) > 1
                recovered += observed == weight
                true_pairs += good
            for pattern in range(4):
                u, w = 1, 0
                for index, (j, v) in enumerate(points):
                    x, y = 1-scale*j, scale*v
                    conjugate = (False, index % 2, x*y % 3 == 2, j < 0)[pattern]
                    u, w = multiply((u, w), (x, -y if conjugate else y))
                assert u*u+w*w == all_norms
                denominator = all_norms//gcd(all_norms, u*u-w*w, 2*u*w)
                assert denominator % angle_bound == 0
                angle_checks += 1
    assert (labels, shared, recovered, true_pairs) == (468, 156, 468, 11)
    print("Small shell labels, overlapping, weights recovered, prime pairs",
          labels, shared, recovered, true_pairs)
    print("Signed denominator controls", angle_checks)


def target():
    primes = [x*x+y*y for x, y in GENERATORS]
    assert primes == [p for p in range(13, 314, 12) if fmpz(p).is_prime()]
    assert all(2*x*y % 12 == 0 for x, y in GENERATORS)
    length = prod(primes)
    assert length.bit_length() == 89 and length < 6*2**87
    count = 3**len(primes)
    wheel = fmpz.primorial_ui(2**24)//6
    exponent = 166_096_409-wheel.bit_length()-length.bit_length()
    assert exponent == 141_899_179 and wheel % 3
    assert 100_000_000*arb(10).log() < 332_192_812*arb(2).log()
    assert 332_192_818*arb(2).log() < 100_000_004*arb(10).log()
    private = 332_192_812-87*(count-1)
    assert 332_192_818//24+1 < 2**24
    assert 2*332_192_818 < 24*private
    assert count*(private-2*length.bit_length()) > 38_560_000_000_000*8
    print("L, slots, a, exposed bits, minimum decimal TB",
          length, count, exponent, private, private*count/8e12)
    print("Signed denominator minimum decimal TB", count*(private-2*length.bit_length())/8e12)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 160
    started = process_time()
    angles()
    poles()
    shell_controls()
    target()
    print("CPU seconds", process_time()-started)
