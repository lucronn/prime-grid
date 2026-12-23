"""A product over one arithmetic progression with 52-bit and 73-bit prime locators."""

from collections import Counter
from fractions import Fraction
from math import comb, lcm
from random import Random

from flint import arb, fmpz, fq_default_ctx

from proth_binary_aligned import odd_lcm

COUNT = 1 << 23
LIMIT = 6 * COUNT - 1
POWER = 186_964_201
FIELD = fq_default_ctx(3, 46, "b")
CONJUGATE = 3**23
ORDER = (CONJUGATE + 1) // 4
ROOT = FIELD.gen() ** ((3**46 - 1) // ORDER)
ZERO, ONE = FIELD.zero(), FIELD.one()
Q = 50_331_707
RING = Q * Q
MARK = Q + 1


def offset(index):
    return 6 * index + 5


def parameters(y):
    """Only two small residues of the input are needed for direct decoding."""
    residue = int(y % RING)
    z = residue * (1 + pow(3, int((y >> 1) % (Q - 1)), Q)) % Q
    return residue, z


def weight(y, z, index):
    d = y + offset(index)
    return (d + 6) * (1 + Q * (z * pow(d, -1, Q) % Q)) % RING


def recover(value, y, z, size):
    """Recover zero, one or two indices. Reject invalid or ambiguous outputs."""
    c = (y + 5) * pow(6, -1, Q) % Q
    low = value * pow(6, -1, Q) % Q
    options = []
    for count in range(3):
        total = (low - count*(c + 1)) % Q
        if total <= count * (size - 1):
            options.append((count, total))
    if len(options) != 1:
        return None
    count, total = options[0]
    if count == 0:
        return () if value == 0 else None
    if count == 1:
        return (total,) if value == weight(y, z, total) else None
    base = 2 * (y + 11) + 6 * total
    high = ((value - base) % RING) // Q
    reciprocal = (high * pow(z, -1, Q) - 2) % Q
    if not reciprocal:
        return None
    product = (2*c + total) * pow(reciprocal, -1, Q) % Q
    square = ((2*c + total)**2 - 4*product) % Q
    root = pow(square, (Q+1)//4, Q)
    difference = min(root, Q - root)
    if not difference or difference**2 % Q != square or (total - difference) % 2:
        return None
    first, second = (total - difference)//2, (total + difference)//2
    if first < 0 or second >= size:
        return None
    if (weight(y, z, first) + weight(y, z, second)) % RING != value:
        return None
    return first, second


def exercise_pairs(residue, z):
    """Generate two distinct labels and synthesize their contributions without weight()."""
    rng = Random(20261218)
    pairs = [(0, COUNT-1), (1, COUNT-2), (0, 1), (COUNT-2, COUNT-1)]
    pairs.extend(sorted(rng.sample(range(COUNT), 2)) for _ in range(2048))
    for first, second in pairs:
        inputs = [residue + offset(i) for i in (first, second)]
        value = sum((d + 6) * pow(MARK, z * pow(d, Q-2, Q) % Q, RING)
                    for d in inputs) % RING
        assert recover(value, residue, z, COUNT) == (first, second)
    print("Full-parameter synthetic boundary and random pair checks", len(pairs))


def code(y_mod, z_mod, index):
    d = (y_mod + offset(index)) % ORDER
    return ROOT ** (z_mod * pow(d, -1, ORDER) % ORDER)


def unpack(value):
    """Return an unordered collection of up to two norm-one field elements."""
    if value == ZERO:
        return ()
    conjugate = value ** CONJUGATE
    if value * conjugate == ONE:
        return (value,)
    product = value / conjugate
    # Four equals one and division by two equals negation in characteristic three.
    disc = value**2 - product
    if not disc.is_square():
        return None
    root = disc.sqrt()
    return (-value + root, -value - root)


def decoded(value, table):
    pair = unpack(value)
    if pair is None or any(key not in table for key in pair):
        return None
    return tuple(sorted(table[key] for key in pair))


def size_bounds():
    assert fmpz(ORDER).is_prime() and ORDER > LIMIT
    assert fmpz(Q).is_prime() and Q % 4 == 3 and RING.bit_length() == 52
    assert ROOT != ONE and ROOT**ORDER == ONE and ROOT**CONJUGATE == ONE / ROOT
    assert (3**46).bit_length() == 73
    odd = odd_lcm(LIMIT)
    while odd % 3 == 0:
        odd //= 3
    h = odd * odd
    assert h % 6 == 1 and h.bit_length() < POWER
    y = h << POWER
    assert y % 6 == 2 and y.bit_length() == 332_192_842
    small, large = y // LIMIT + 1, y // 5 + 1
    assert y % LIMIT == y % 5 == 0
    # A prefix interval proves both decimal lengths with small integer arithmetic.
    for number, digits in [(small, 100_000_002), (large, 100_000_009)]:
        shift = number.bit_length() - 96
        prefix = number >> shift
        low_log = (arb(prefix).log() + shift * arb(2).log()) / arb(10).log()
        high_log = (arb(prefix + 1).log() + shift * arb(2).log()) / arb(10).log()
        assert low_log > digits - 1 and high_log < digits
    y_mod = int(y % ORDER)
    low = int((y >> 1) % 46)
    z_mod = y_mod * (1 + pow(3, low, ORDER)) % ORDER
    assert (y_mod, low, z_mod) == (19_223_942_141, 0, 14_912_089_575)
    assert y_mod + LIMIT < ORDER
    sample = [0, 1, 83, COUNT // 2, COUNT - 2, COUNT - 1]
    residue, z = parameters(y)
    c = (residue + 5) * pow(6, -1, Q) % Q
    assert (residue % Q, c, z) == (8576546, 9818043, 17153092)
    assert COUNT < c and 2*(c + COUNT) < Q
    assert (y >> 1) % (Q - 1) == 0
    assert recover(0, residue, z, COUNT) == ()
    for i in sample:
        first = weight(residue, z, i)
        assert recover(first, residue, z, COUNT) == (i,)
        for j in sample:
            if i < j:
                mixed = (first + weight(residue, z, j)) % RING
                assert recover(mixed, residue, z, COUNT) == (i, j)
    print("52-bit residues Y mod Q², Z mod Q, c", residue, z, c)
    print("Synthetic pair 0 and K-1", (weight(residue, z, 0) + weight(residue, z, COUNT-1)) % RING)
    exercise_pairs(residue, z)
    table = {code(y_mod, z_mod, j): j for j in sample}
    assert len(table) == len(sample)
    cases = 0
    for a in table:
        assert decoded(a, table) == (table[a],)
        for b in table:
            if table[a] < table[b]:
                assert decoded(a + b, table) == (table[a], table[b])
                cases += 1
    print("Full L, h, Y bit lengths", odd.bit_length(), h.bit_length(), y.bit_length())
    print("Endpoint bits", small.bit_length(), large.bit_length())
    print("Tag order, Y residue, Z residue, synthetic pairs", ORDER, y_mod, z_mod, cases)
    assert y % 3**16 == 31_591_766
    assert 3**14 < COUNT < 3**15 and 2 * 3**16 * LIMIT * COUNT < (1 << 80)
    assert y.bit_length() > 80


def model():
    rate = Fraction(12, 10**8)
    bound = Fraction()
    for j in range(1, 8):
        weight = (-1)**(j - 1) * (j - comb(j, 2))
        correction = 1 - Fraction(2 * comb(j, 2), LIMIT - 1) if weight > 0 else 1
        bound += weight * comb(COUNT, j) * rate**j * correction
    assert bound > Fraction(55257, 100000)
    print("Conditional one-or-two model", float(bound))


def multiply(left, right, trit=None):
    """Sparse polynomial product, optionally keeping just one ternary section."""
    output = {}
    for i, a in left.items():
        for j, b in right.items():
            exponent = i + j
            if trit is not None:
                if exponent % 3 != trit:
                    continue
                exponent //= 3
            output[exponent] = output.get(exponent, ZERO) + a*b
    return {e: c for e, c in output.items() if c != ZERO}


def coefficient(y, labels):
    """Literal formal series coefficient using rational-function sectioning."""
    denominator = {0: ONE}
    for j in labels:
        denominator = multiply(denominator, {0: ONE, y + offset(j): -ROOT})
    numerator = {i: -(i % 3)*c for i, c in denominator.items() if i % 3}
    z = y * (3**(y // 2) + 1)
    index = z
    squares = []
    steps = 0
    while index:
        residue = steps % 46
        if residue == len(squares):
            squares.append(multiply(denominator, denominator))
            denominator = {i: c**3 for i, c in denominator.items()}
        index, trit = divmod(index, 3)
        numerator = multiply(numerator, squares[residue], trit)
        steps += 1
    return numerator.get(0, ZERO), steps


def ring_product(left, right, parity=None):
    """Polynomial product modulo Q², optionally retaining a binary section."""
    result = {}
    for i, a in left.items():
        for j, b in right.items():
            exponent = i + j
            if parity is not None:
                if exponent % 2 != parity:
                    continue
                exponent //= 2
            result[exponent] = (result.get(exponent, 0) + a*b) % RING
    return {i: a for i, a in result.items() if a}


def ring_coefficient(y, labels):
    """Build the weighted logarithmic derivative and section it, without any prime tests."""
    denominator, numerator = {0: 1}, {}
    for j in labels:
        d = y + offset(j)
        factor = {0: 1, d: -MARK}
        numerator = ring_product(numerator, factor)
        for k, a in denominator.items():
            numerator[k+d] = (numerator.get(k+d, 0) + a*(d+6)*MARK) % RING
        denominator = ring_product(denominator, factor)
    index = y * (3**(y // 2) + 1)
    while index:
        index, bit = divmod(index, 2)
        reflected = {i: (-a if i % 2 else a) for i, a in denominator.items()}
        numerator = ring_product(numerator, reflected, bit)
        denominator = ring_product(denominator, reflected, 0)
    assert denominator.get(0) == 1
    return numerator.get(0, 0)


def compressed(y, labels):
    """Skip the low Y/2 trits on each geometric series via a modular power."""
    exponent = y // 2
    assert exponent > y.bit_length()
    z_mod = y * (pow(3, exponent, ORDER) + 1) % ORDER
    result = ZERO
    small_y, small_z = parameters(y)
    total = 0
    for j in labels:
        d = y + offset(j)
        # The single surviving shift b satisfies y + 3^exponent b = 0 mod d.
        b = (-y * pow(3, -exponent, d)) % d
        if b == y:
            result += code(y, z_mod, j)
            total += weight(small_y, small_z, j)
    return result, total % RING


def compare():
    hist = Counter()
    checked = exact_steps = recovered = 0
    batches = [(size, 1) for size in (1, 2, 3, 4, 5, 8, 16, 32, 64)]
    batches.extend((size, 2) for size in (1, 2, 3, 4, 5, 8))
    for size, power in batches:
        indices = range(size)
        h = lcm(*(offset(j) for j in indices))
        if power == 2:
            h = lcm(*(i for i in range(1, 6*size) if i % 6 in (1, 5)))**2
        for m in range(h.bit_length(), h.bit_length() + 18):
            y = h << m
            if y % 3 != 2:
                continue
            z_mod = y * (1 + pow(3, y // 2, ORDER)) % ORDER
            assert z_mod and all((y + offset(j)) % ORDER for j in indices)
            table = {code(y, z_mod, j): j for j in indices}
            assert len(table) == size
            primes = []
            for j in indices:
                n = 1 + y // offset(j)
                prime = bool(fmpz(n).is_prime())
                assert prime == (pow(3, (n - 1) // 2, n) == n - 1)
                if prime:
                    primes.append(j)
                checked += 1
            result, scalar = compressed(y, indices)
            small_y, small_z = parameters(y)
            assert small_z and all((small_y + offset(j)) % Q for j in indices)
            expected = sum((key for key, j in table.items() if j in primes), ZERO)
            assert result == expected
            assert scalar == sum(weight(small_y, small_z, i) for i in primes) % RING
            if power == 1 and ((size == 1 and m <= 10) or (size == 2 and m == 7)):
                direct, steps = coefficient(y, indices)
                assert direct == result
                assert ring_coefficient(y, indices) == scalar
                exact_steps += steps
                print("Literal coefficient: Y, hits, section steps", y, primes, steps)
            hist[len(primes)] += 1
            if len(primes) <= 2:
                assert decoded(result, table) == tuple(primes)
                assert recover(scalar, small_y, small_z, size) == tuple(primes)
            # An exact left-half count also works with three or more hits.
            lo, hi = 0, size
            while hi - lo > 1:
                mid = (lo + hi) // 2
                if compressed_count(y, range(lo, mid)):
                    hi = mid
                else:
                    lo = mid
            if primes:
                assert lo in primes
                recovered += 1
            else:
                assert lo == size - 1
    assert (checked, hist, exact_steps, recovered) == (1422, {0: 77, 1: 45, 2: 11, 3: 2}, 6954, 58)
    print("Candidate checks, hit histogram, literal steps, localizations",
          checked, sorted(hist.items()), exact_steps, recovered)


def compressed_count(y, indices):
    return sum((y * (pow(3, y//2, y + offset(i)) + 1)) % (y + offset(i)) == 0
               for i in indices)


def section_checks():
    """Compare individual ternary sections to the original periodic streams."""
    runs = 0
    for y in (80, 320, 7040):
        for d in (y + 5, y + 11):
            for length in range(1, 9):
                step = 3**length
                residue = y % step
                t = residue * pow(d, -1, step) % step
                shift = (t*d - residue)//step
                assert 0 <= shift < d
                for k in (shift, shift + 1, shift + d, shift + 2*d):
                    exponent = k * step + residue
                    if (k - shift) % d:
                        assert exponent % d
                    else:
                        assert exponent % d == 0
                        assert exponent//d == t + step*((k-shift)//d)
                    runs += 1
    print("Direct ternary sections", runs)


if __name__ == "__main__":
    size_bounds()
    model()
    section_checks()
    compare()
