"""Fixed-index singular probes and actual section collisions for the interval sieve."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import isqrt, lcm

from flint import fmpz

from proth_binary_interval import COUNT, POWER, Q, offset
from proth_interval_alias import power
from proth_interval_nodes import interval

BITS = 332_192_842
SAMPLE = (175 << 88) + 1
FIELD = 30 * SAMPLE + 1
ROOT = 1 << 30


def full_size():
    assert fmpz(SAMPLE).is_prime() and SAMPLE.bit_length() == 96
    assert fmpz(FIELD).is_prime() and pow(ROOT, SAMPLE, FIELD) == 1 and ROOT != 1
    _, y = interval()
    residue = int(y % SAMPLE)
    assert y.bit_length() == BITS
    assert residue == 13_877_541_526_469_901_606_593_194_742
    print("Example q, field, Y mod q, root^Y", SAMPLE, FIELD, residue, pow(ROOT, residue, FIELD))
    threshold = Fraction(COUNT * (BITS // 95), 4 * 10**26)
    assert threshold < Fraction(734, 10**16)
    print("Divisors per nonzero difference, batch false-zero upper bound",
          BITS // 95, float(threshold))

    assert (Q + 1)**200 < 1 << 5117 and 3**5 < 2**8
    for dimension, steps in [(600, 9_500_000), (1150, 160_000), (1, 13_000_000)]:
        if dimension == 1:
            t = 192  # Arbitrary 96-bit prime, scalar residues modulo its square.
        else:
            degrees = sum(int(fmpz(i).euler_phi()) for i in range(1, dimension + 1))
            t = ((300 + degrees) * 5117 + 199) // 200
        main = POWER - 2*t - 3 - (8*steps + 4)//5
        error = BITS//2 + 56
        assert main > error and POWER > t + 3
        print("Dimension, period bits, preceding steps, main and error exponents",
              dimension, t, steps, main, error)


def shift(y, j, k):
    """Use the actual low index y in every section."""
    d = y + offset(j)
    return -y * pow(3, -k, d) % d


def signature(y, j, k, modulus):
    """Reduced monomial and denominator exponents, including the marker."""
    b = shift(y, j, k)
    d = y + offset(j)
    radix = pow(3, k, d * modulus)
    u, rem = divmod(y + radix*b, d)
    assert rem == 0
    return b % modulus, u % modulus, radix % modulus


def trajectory():
    y = 18_865 << 97
    late, early = y // 2, 135_636
    assert all(fmpz(1 + y//offset(j)).is_prime() for j in range(2))
    assert late % 2 == early % 2 == 0
    matches = []
    for k in (late, early):
        hits = [j for j in range(2) if shift(y, j, k) == y]
        matches.append(hits)
        for j in range(2):
            for delay in (0, 1):
                b = shift(y, j, k-delay)
                assert b > 4 and 3**(early - 1) // (y + offset(j)) > 4
                assert signature(y, j, k-delay, 72) == signature(y, j, late-delay, 72)
                if k == early:
                    # Literal powers are affordable on this earlier part of the same orbit.
                    d = y + offset(j)
                    u = y * pow(d, -1, 3**(k-delay)) % 3**(k-delay)
                    assert (u*d-y) // 3**(k-delay) == b
    assert matches == [[0, 1], []]
    for matrix in product(range(9), repeat=4):
        assert power(matrix, 4, 9) == power(matrix, 76, 9)
    print("Same r=Y at two section lengths, coefficient supports, matrices",
          early, late, matches, 9**4)
    print("Earlier node, c values", [
        (y+offset(j)-shift(y, j, early))//offset(j) for j in range(2)
    ])


def leading_product(values, field):
    """Coefficients of 1,s,t,s²,st,t² in product_j(values[j]+s+j*t)."""
    a, b, c, d, e, f = 1, 0, 0, 0, 0, 0
    for j, value in enumerate(values):
        a, b, c, d, e, f = (
            value*a % field, (value*b+a) % field, (value*c+j*a) % field,
            (value*d+b) % field, (value*e+c+j*b) % field, (value*f+j*c) % field
        )
    if a:
        return []
    if b:
        return [c * pow(b, -1, field) % field]
    if d:
        total, pair = [z * pow(d, -1, field) % field for z in (e, f)]
        gap = isqrt(total*total - 4*pair)
        assert gap*gap == total*total - 4*pair
        return [(total-gap)//2, (total+gap)//2]
    return None


def finite_part(y, j, b, q):
    """Normalize a singular stream at x=1+q, retaining two q-adic digits."""
    d = y + offset(j)
    if d % q == 0:
        assert d // offset(j) > q
        return None
    numerator = (pow(1+q, b, q*q) - pow(1+q, y, q*q)) % (q*q)
    denominator = (1 - pow(1+q, d, q*q)) % (q*q)
    assert numerator % q == denominator % q == 0
    return d * (numerator//q) * pow(denominator//q, -1, q) % q


def reconstruct(y, j, start, q):
    """Consecutive constant terms identify the carry and finally the initial shift."""
    d = y + offset(j)
    digits, radix = 0, 1
    k = start
    current = finite_part(y, j, shift(y, j, k), q)
    while radix < d:
        k += 1
        following = finite_part(y, j, shift(y, j, k), q)
        carry = ((2*y+current-3*following) * pow(d, -1, q)) % q
        assert 0 <= carry <= 2
        digits += radix * carry
        radix *= 3
        current = following
    assert (-d * digits) % radix == shift(y, j, start)
    return k-start


def fixed_targets():
    """Check true hits, randomized-field method and normalized numerator jets."""
    histogram = Counter()
    checked = 0
    collisions = 0
    reconstructions = 0
    carries = 0
    for size in (1, 2, 4, 8, 16, 32):
        labels = range(size)
        h = lcm(*(offset(j) for j in labels))
        for m in range(h.bit_length(), h.bit_length() + 32):
            y = h << m
            if y % 3 != 2:
                continue
            n = [1 + y // offset(j) for j in labels]
            expected = [j for j in labels if fmpz(n[j]).is_prime()]
            powers = [shift(y, j, y//2) for j in labels]
            assert [j for j in labels if powers[j] == y] == expected
            histogram[len(expected)] += 1
            checked += size
            for j, b in enumerate(powers):
                radix = 1 << (y.bit_length() + 1)
                d = y + offset(j)
                wrapped = ((b - y) * pow(radix, -1, d)) % d
                direct = (-y * (1 + pow(3, -y//2, d)) * pow(radix, -1, d)) % d
                assert wrapped == direct and (wrapped == 0) == (j in expected)
            jets = [finite_part(y, j, b, SAMPLE) for j, b in enumerate(powers)]
            assert jets == [(y-b) % SAMPLE for b in powers]
            if size <= 4 and y >= 320:
                for j in labels:
                    carries += reconstruct(y, j, y//2 - y.bit_length(), SAMPLE)
                    reconstructions += 1
            reference = pow(ROOT, y, FIELD)
            phases = [(pow(ROOT, b, FIELD)-reference) % FIELD for b in powers]
            answer = expected if len(expected) <= 2 else None
            assert leading_product(jets, SAMPLE) == leading_product(phases, FIELD) == answer
            for small in (3, 5, 7, 11):
                false = [j for j in labels if j not in expected and (powers[j]-y) % small == 0]
                collisions += len(false)
    assert collisions > 0
    print("Candidate checks, multiplicities, false zeroes over four tiny primes",
          checked, sorted(histogram.items()), collisions)
    print("Initial shifts reconstructed from finite parts, carry steps", reconstructions, carries)


if __name__ == "__main__":
    trajectory()
    fixed_targets()
    full_size()
