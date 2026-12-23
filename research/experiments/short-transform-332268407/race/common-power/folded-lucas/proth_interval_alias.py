"""Test what is lost by replacing formal interval sections with point values."""

from itertools import product
from math import lcm, prod

from flint import fmpz

from proth_binary_interval import COUNT, Q, RING, MARK, offset


def true_scale():
    # Phi_a(Q) is bounded by (Q+1)^phi(a) using its complex roots.
    assert (Q + 1)**200 < 1 << 5117
    gap = 1 << 51
    for dimension, steps in [(4096, 126_000_000), (6535, 160)]:
        totients = sum(int(fmpz(a).euler_phi()) for a in range(1, dimension + 1))
        bits = ((300 + totients)*5117 + 199)//200
        assert bits + 1 + (8*steps + 4)//5 < 332_192_810
        assert 3**5 < 2**8 and 3**2 > 2**3
        size = 332_192_842 + (COUNT * 332_192_842) + bits + 2
        assert size < 3 * (gap - steps) // 2
        print("Dimension, trailing steps, totient sum, period bits bound",
              dimension, steps, totients, bits)


def matrix_product(a, b, modulus):
    x, y, z, w = a
    p, q, r, s = b
    return ((x*p + y*r) % modulus, (x*q + y*s) % modulus,
            (z*p + w*r) % modulus, (z*q + w*s) % modulus)


def power(matrix, n, modulus):
    result = (1, 0, 0, 1)
    while n:
        if n % 2:
            result = matrix_product(result, matrix, modulus)
        matrix = matrix_product(matrix, matrix, modulus)
        n //= 2
    return result


def check_matrix_period():
    # Dimension 2 and modulus 3² include singular, nilpotent and nondiagonalizable cases.
    period = 3**2 * (3 - 1) * (3 + 1)
    for matrix in product(range(9), repeat=4):
        assert power(matrix, 4, 9) == power(matrix, 4 + period, 9)
    print("Matrix checks", 9**4)
    return period


def crt(values, moduli):
    modulus = prod(moduli)
    answer = 0
    for value, n in zip(values, moduli):
        cofactor = modulus // n
        answer += value * cofactor * pow(cofactor, -1, n)
    return answer % modulus


def shifts(y, residue, k, offsets):
    radix = 3**k
    assert 0 < residue < radix
    result = []
    for a in offsets:
        d = y + a
        b = -residue * pow(radix, -1, d) % d
        u, rem = divmod(residue + radix*b, d)
        assert not rem and 0 < u < radix
        result.append((b, u))
    return result


def numerator(y, offsets, k, terms, x, t, modulus):
    result, den = 0, 1
    t_power = pow(t, 3**k, modulus)
    for a, (b, u) in zip(offsets, terms):
        factor = 1 - t_power*pow(x, y + a, modulus)
        term = (y + a + 6) * pow(t, u, modulus) * pow(x, b, modulus)
        result = (result * factor + term * den) % modulus
        den = den * factor % modulus
    return result


def scaled(y, period, depth, fabricated=False):
    # At Y=7040 both positions are primes. At Y=450560 only the second is prime.
    offsets = [5, 11]
    n = [y//a + 1 for a in offsets]
    assert y == lcm(*offsets) * (y // lcm(*offsets))
    exponent = y // 2
    gap = 160
    base = 3**(exponent - gap)
    index = y
    assert (1 + period) * 3**depth < min(n) - 4
    if fabricated:
        residues = [(-pow(3, exponent, p) - 1) * pow(base, -1, p) % p for p in n]
        index += y * base * crt(residues, n)
    original = shifts(y, index, exponent, offsets)
    hits = [j for j, (b, _) in enumerate(original) if b == y]
    if fabricated:
        assert hits == [0, 1]
    else:
        assert hits == [i for i, p in enumerate(n) if fmpz(p).is_prime()]
    comparisons = 0
    for mask in range(1 << len(hits)):
        removed = {j for pos, j in enumerate(hits) if mask & (1 << pos)}
        values = [-pow(3, gap, p) if i in removed else 0 for i, p in enumerate(n)]
        alternate = index + y * period * base * crt(values, n)
        assert alternate % base == index % base
        assert alternate < 3**(exponent - depth)
        for step in range(depth + 1):
            k = exponent - step
            before = shifts(y, index, k, offsets)
            after = shifts(y, alternate, k, offsets)
            for j, ((b, u), (other_b, other_u)) in enumerate(zip(before, after)):
                delta = -offsets[j]*period*3**step if j in removed else 0
                assert other_b == b + delta and (other_u - u) % period == 0
                assert min(b, u, other_b, other_u) >= 4
            if step == 0:
                assert {j for j, (b, _) in enumerate(after) if b == y} == set(hits) - removed
            # The exponent certificate above covers all matrix pairs, too.
            if period == 72 and y == 7040:
                for x, t in product(range(9), repeat=2):
                    left = numerator(y, offsets, k, before, x, t, 9)
                    right = numerator(y, offsets, k, after, x, t, 9)
                    assert left == right
                    comparisons += 1
    print("Y, synthetic start, hit positions, masks, scalar checks",
          y, fabricated, hits, 1 << len(hits), comparisons)


def actual_ring():
    # Keep the actual Q² marker and a prime-bearing batch for a separate control.
    h, m = 18_865, 97
    y = h << m
    n = [1 + y//i for i in (5, 11)]
    assert y % 3 == 2 and all(fmpz(v).is_prime() for v in n)
    period = Q * (Q - 1)
    # No giant integer 3^E is needed. Check u only modulo Q, which fixes MARK^u.
    exponent = y // 2
    gap = 2_000
    assert 3**gap > y * period * prod(n)
    base = pow(3, exponent - gap, RING)
    ratios = []
    for mask in range(4):
        c = crt([-pow(3, gap, v) if (mask >> i) & 1 else 0 for i, v in enumerate(n)], n)
        residue = y*(1 + period*base*c) % RING
        result, denominator, target = 0, 1, 0
        for i, a in enumerate((5, 11)):
            d = y + a
            removed = (mask >> i) & 1
            shift = y - removed*a*period
            radix = pow(3, exponent, d)
            r = y*(1 + period*pow(3, exponent-gap, d)*c) % d
            assert (-r * pow(radix, -1, d)) % d == shift
            u = (residue + pow(3, exponent, Q)*shift) * pow(d, -1, Q) % Q
            term = (d + 6) * pow(MARK, u, RING) % RING
            if shift == y:
                target = (target + term) % RING
            factor = 1 - pow(MARK, pow(3, exponent, Q), RING) * pow(2, d, RING)
            result = (result*factor + denominator*term*pow(2, shift, RING)) % RING
            denominator = denominator*factor % RING
        ratios.append((target, result, denominator))
    assert len({row[0] for row in ratios}) == 4
    assert len({row[1:] for row in ratios}) == 1
    print("Q² test m, distinct requested coefficients, same node numerator and denominator",
          m, [row[0] for row in ratios], ratios[0][1:])


if __name__ == "__main__":
    true_scale()
    small_period = check_matrix_period()
    scaled(7040, small_period, 1)
    scaled(450560, small_period, 5)
    scaled(450560, small_period, 5, True)
    actual_ring()
