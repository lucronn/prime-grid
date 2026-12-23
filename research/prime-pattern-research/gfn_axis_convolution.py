"""Check the folded-block cache bound and its state-density premise."""

from collections import Counter
from itertools import product
from math import cos, isqrt, pi, prod, sin, sqrt

from structure import strong_prime_check


N = 1 << 21
DRAW = 1 << 14
D = 55_826_137_939
C = (16 * D) ** 4


def root(q, order):
    """Return an element of the requested power-of-two order."""
    assert (q - 1) % order == 0
    for base in range(2, q):
        w = pow(base, (q - 1) // order, q)
        if pow(w, order // 2, q) == q - 1:
            return w
    raise ArithmeticError("missing root")


def fields():
    result = []
    for multiplier in range(2105, 0, -1):
        q = multiplier * (N // 4) + 1
        if strong_prime_check(q):
            assert 2**29 < q < 2**31 and (q - 1) % (2 * N)
            assert pow(C, N, q) != q - 1
            for width in (8, 16):
                root(q, 2 * N // width)
            result.append(q)
            if len(result) == 11:
                return result
    raise ArithmeticError("missing transform field")


def check_orbits():
    checked = 0
    for q in (17, 41, 97, 193, 257):
        length = 4
        while (q - 1) % (2 * length) == 0:
            w = root(q, 2 * length)
            half = [pow(w, h, q) for h in range(length)]
            for j in range(1, q):
                angles = [pi * (j * a % q) / q for a in half]
                total = sum(sin(t) ** 2 for t in angles)
                orbit = 2 * sum(cos(2 * t) for t in angles)
                assert abs(orbit) < sqrt(q) + 1e-10
                assert abs(total - (length / 2 - orbit / 4)) < 1e-10
                checked += 1
            length *= 2
    print("Orbit and half-sum checks", checked)


def fold(values, width, twist, q):
    return tuple(sum(x * pow(twist, h, q) for h, x in enumerate(values[i::width])) % q
                 for i in range(width))


def multiply(left, right, twist, q):
    size = len(left)
    out = [0] * size
    for i, a in enumerate(left):
        for j, b in enumerate(right):
            out[(i + j) % size] += a * b * (twist if i + j >= size else 1)
    return tuple(x % q for x in out)


def check_toy():
    """Use all two-bin tables. Let a rounding adversary choose any compatible result."""
    n, width, q, c, w = 8, 2, 17, 4, 2
    modulus = c**n + 1
    y = (modulus - 2) // 3
    numerators = [y * c**(n - 1 - i) % modulus for i in range(n)]
    # The midpoint draws are 1/4 and 3/4, and the error allowance is 1/10.
    allowed = []
    for a in numerators:
        counts = []
        for midpoint in (1, 3):
            lo = (20 * a + (5 * midpoint - 2) * modulus) // (20 * modulus)
            hi = (20 * a + (5 * midpoint + 2) * modulus) // (20 * modulus)
            counts.append(range(lo, hi + 1))
        allowed.append(counts)
    assert pow(w, n // width, q) == q - 1
    assert (c**width - w) % q and (6**width - w) % q == 0
    denom = (c, -1)
    square_roots = Counter()
    for image in product(range(q), repeat=width):
        square_roots[multiply(image, image, w, q)] += 1
    assert max(square_roots.values()) <= 2**width

    images = {}
    envelope = Counter()
    for bits in product(range(2), repeat=n):
        residuals = [a - b * modulus for a, b in zip(numerators, bits)]
        emitted = [c * r - (residuals[i - 1] if i else -residuals[-1])
                   for i, r in enumerate(residuals)]
        assert all(x % modulus == 0 for x in emitted)
        digits = [x // modulus for x in emitted]
        assert sum(x * c**i for i, x in enumerate(digits)) % modulus == y
        image = fold(digits, width, w, q)
        images[bits] = image
        shifted = multiply(denom, fold(bits, width, w, q), w, q)
        assert tuple((a + b) % q for a, b in zip(image, shifted)) == images[(0,) * n]
        assert multiply(image, image, w, q) == fold(multiply(digits, digits, -1, q), width, w, q)
        envelope[image] += prod(sum(bit in choices for choices in pair)
                                for bit, pair in zip(bits, allowed))

    attainable = Counter()
    for table in product(range(2), repeat=n):
        choices = [pair[t] for t, pair in zip(table, allowed)]
        attainable.update({images[bits] for bits in product(*choices)})
    assert all(attainable[t] <= envelope[t] for t in attainable)
    assert sum(envelope.values()) == 3**n
    target = images[(0,) * n]
    assert attainable[target] == 2**n and envelope[target] < 3**n
    print("Toy vectors, tables, envelope mass numerator, zero-choice hits, target mass numerator",
          len(images), 2**n, sum(envelope.values()), attainable[target], envelope[target])


def campaign(primes):
    """Round every inequality in the direction that admits more matches."""
    jobs, retries = 1_578_221, 3_143_905
    slots = jobs * 333_192_839 + retries * (1 << 20)
    assert slots < 2**51 and len(primes) < 16
    # e < 2.719 by the exponential series. Use (1+1/L)^L < e.
    assert 2719**128 < 2**185 * 1000**128 and 2719**8 < 2**12 * 1000**8
    assert (1 + 2**100)**16 < 2 * 2**1600
    assert 65 * (DRAW - 32) > 64 * (DRAW + 1)
    assert 2 * 64 * 34 > 65**2
    for m, ambiguity in ((8, 12), (16, 185)):
        length = N // m
        assert length - isqrt(max(primes)) - 1 > 40 * (100 + 31)
        assert length - 2 * (isqrt(2**31) + 1) > 8 * 34 * (100 + 31)
        # Recipient slots, prior or precomputed slots, all block and field pairs,
        # a menu of 256 maps, m shifts, m permutations and an arbitrary scalar.
        choices = 2**51 * 2**52 * length**2 * 16**2 * 256 * m**2 * 2**31
        count_bits = choices.bit_length() - 1
        assert choices == 2**count_bits
        exponent = count_bits + ambiguity + m // 2 + 1 - 29 * m
        assert exponent <= -11
        print("Width, union bits, match bound exponent", m, count_bits, exponent)
    print("Slots, octets and bytes per step", slots, len(primes) * N // 8, len(primes) * N * 4)
    for total, work in ((112524.879600, 107220.353782), (113642.206628, 108304.9971)):
        print("Percent of step and proportional middle time for one percent net",
              total / work, total / work * 156153352 / 66891776)


def profile(y, modulus, n, denominator):
    """Obtain the exact inverse fractions from one scalar residue Y."""
    middle = [0] * 16
    ambiguous = 0
    numerator = y
    for i in reversed(range(n)):
        middle[i % 16] += int(denominator * min(numerator, modulus - numerator) >= modulus)
        distance = abs((2 * DRAW * numerator) % (2 * modulus) - modulus)
        ambiguous += int(distance * 10**11 <= 2457 * 2 * DRAW * modulus)
        numerator = numerator * C % modulus
    assert numerator == -y % modulus
    octets = [middle[i] + middle[i + 8] for i in range(8)]
    return min(octets), min(middle), ambiguous


def scaled(scale):
    components = (13, 17, 101, 271, 839)
    assert D == 11 * prod(components)
    w = 1
    for prime in components:
        power = prime
        while power < 2**37:
            power *= prime
        w *= power
    assert w.bit_length() == 198
    for n in (128, 256, 512, 1024):
        denominator, minimum = (64, 5) if n == 1024 else (16, 6)
        modulus = C**n + 1
        exponent, remainder = divmod(D**(4 * n), w)
        assert not remainder
        assert profile(3 * scale, modulus, n, denominator)[:2] == (0, 0)
        z, first, samples = 1, None, []
        for position, bit in enumerate(bin(exponent)[2:], 1):
            raw = z * z * (3 if bit == "1" else 1)
            if first is None and raw >= modulus:
                first = position
            z = raw % modulus
            if first is not None:
                samples.append(profile(z * scale % modulus, modulus, n, denominator))
                if len(samples) == 12:
                    break
        assert len(samples) == 12
        assert pow(3, exponent >> (exponent.bit_length() - position), modulus) == z
        misses8 = [first + i for i, (a, _, j) in enumerate(samples)
                   if 64 * a < minimum * n or 16 * j > n]
        misses16 = [first + i for i, (_, b, _) in enumerate(samples) if 128 * b < minimum * n]
        print("Length, first reduction, misses8, misses16, max ambiguous, lowest middle counts",
              n, first, misses8, misses16, max(j for _, _, j in samples),
              min(a for a, _, _ in samples), min(b for _, b, _ in samples))


if __name__ == "__main__":
    primes = fields()
    print("Field multipliers", [q // (N // 4) for q in primes])
    check_orbits()
    check_toy()
    campaign(primes)
    scaled(prod(primes[:6]))
