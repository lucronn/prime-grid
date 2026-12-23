"""Signed relation checks for promised-witness cyclic power certificates."""

from fractions import Fraction
from itertools import combinations, product
from time import process_time

from flint import arb, ctx, fmpz, fmpz_mat


M = 332_192_807
ATTEMPTS = 3_802_347
YEAR = 365 * 86_400
GATE_SECONDS = Fraction(2_256_001, 332_192_808)


def signed_rows(width):
    """One representative of each nonzero signed ternary row up to overall sign."""
    for row in product(range(-3, 4), repeat=width):
        if 0 < sum(map(abs, row)) <= 3 and next(x for x in row if x) > 0:
            yield list(row)


def minors():
    expected = [(3, 0, 1), (66, 6, 7), (4495, 871, 91), (635376, 177542, 1617)]
    for width, counters in enumerate(expected, 1):
        total = singular = sharp = 0
        for rows in combinations(signed_rows(width), width):
            det = abs(int(fmpz_mat(list(rows)).det()))
            total += 1
            if det == 0:
                singular += 1
                continue
            valuation = (det & -det).bit_length() - 1
            assert valuation <= width
            sharp += valuation == width
        assert (total, singular, sharp) == counters
        print("Width, all minors, singular, sharp", width, total, singular, sharp)
    # A high-valence tree can attain equality. An odd cycle can exceed 2^r in size.
    for width in (3, 7, 17, 39):
        rows = [[1, 1, 1] + [0] * (width - 3)]
        for i in range(1, width):
            row = [-1] + [0] * (width - 1)
            row[i] = 2
            rows.append(row)
        assert abs(fmpz_mat(rows).det()) == 1 << width
    assert fmpz_mat([[2, -1, 0], [0, 2, -1], [1, 0, 2]]).det() == 9


def signatures(m):
    """Compare powers in an actual prime field with the abstract 2-primary tests."""
    h = 281
    size = 1 << m
    p = 1 + h * size
    assert fmpz(p).is_prime() and fmpz(h).is_prime()
    assert pow(3, (p - 1) // 2, p) == p - 1 and pow(3, size, p) != 1
    g = pow(3, h, p)
    rows = list(signed_rows(2))
    assert len(rows) == 12
    table = {}
    for v in range(size):
        y = pow(g, v, p)
        pattern = []
        for a, b in rows:
            actual = pow(g, a, p) * pow(y, b, p) % p
            formal = (a + b * v) % size
            assert (actual == 1) == (formal == 0)
            assert (actual == p - 1) == (formal == size // 2)
            pattern.extend((actual == 1, actual == p - 1))
        table[v] = (v % 2, tuple(pattern))
    return table


def literal_generator():
    big = signatures(11)
    small = signatures(9)
    lookup = {pattern: v for v, pattern in small.items()}
    # A single sign bit, rank at most two, and 24 inequality tests allow J=9.
    assert 2 + 1 + 1 + (24).bit_length() == 9
    assert set(big.values()) == set(small.values())
    for v, pattern in big.items():
        w = lookup[pattern]
        # Choose one literal exponent of 3 with the same odd component via CRT.
        residue = (17 * v + 1) % 281
        old = v + ((residue - v) * pow(2048, -1, 281) % 281) * 2048
        new = w + ((residue - w) * pow(512, -1, 281) % 281) * 512
        assert old % 281 == new % 281 and big[old % 2048] == small[new % 512]
        for a, b in signed_rows(2):
            left = pow(3, a + b * old, 575_489)
            right = pow(3, a + b * new, 143_873)
            assert (left == 1, left == 575_488) == (right == 1, right == 143_872)
    print("Original 2-part assignments and distinct signatures", len(big), len(lookup))


def shifted_cycles():
    """An unbalanced signed identification fixes twice a label, including its lift bit."""
    checks = 0
    for m in (3, 4, 5):
        modulus = 1 << m
        half = modulus // 2
        for x, y, shift in product(range(modulus), range(modulus), range(-3, 4)):
            if (2 * x + shift * y) % half:
                continue
            sigma = (2 * x + shift * y) // half % 4
            assert ((sigma * half - shift * y) // 2 - x) % modulus == 0
            for r, c, sign in product(range(-3, 4), range(-2, 3), range(2)):
                original = (r * x + c * y - sign * half) % modulus
                lifted = (2 * c - r * shift) * y + (r * sigma - 2 * sign) * half
                assert lifted % (2 * modulus) == 2 * original
                checks += 1
    print("Shifted equalities and inequalities", checks)


def shifted_bits(t):
    return 449 + (517 * (t + 1) + 199) // 200


def budget():
    assert 6**200 < 1 << 517
    assert (M - 28) // 2 + 1 == 166_096_390
    assert (M - 56) // 3 + 1 == 110_730_918
    assert shifted_bits(3020) == 8259 and 3020 + 144 == 3164
    costs = [
        (M, 332_192_663, 128_507_681),
        (166_096_390, 166_096_246, 64_253_748),
        (110_730_918, 110_730_774, 42_835_770),
    ]
    capacity = YEAR / GATE_SECONDS
    print("One year of products, per attempt", int(capacity), float(capacity / ATTEMPTS))
    for goal, simple, shifted in costs:
        assert simple + 144 == goal
        assert shifted_bits(shifted - 1) < goal <= shifted_bits(shifted)
        for steps in (simple, shifted):
            years = steps * ATTEMPTS / capacity
            print("Target bits, products, annual tests, years at fixed cost",
                  goal, steps, int(capacity / steps), round(float(years), 2))


def screen_target():
    """A conditional operating target for a cheap filter ahead of two full attempts."""
    count = 4_798_585
    cutoff = 17_183_108_573
    density = arb.const_euler().exp() * arb(cutoff).log() / (M * arb(2).log())
    assert density > arb(1) / 5_486_000
    recall = arb(81) / 100
    success = 1 - (1 - recall / 5_486_000)**count - arb(1) / 600
    assert success > arb(1) / 2
    remaining = YEAR - 3 * 2_256_001
    assert count * 750 * GATE_SECONDS < remaining
    print("Conditional screen probability floor", success)
    print("Screen seconds per label and year slack at 750 products",
          remaining / count, float(remaining - count * 750 * GATE_SECONDS))


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 100
    start = process_time()
    minors()
    literal_generator()
    shifted_cycles()
    budget()
    screen_target()
    print("CPU seconds", round(process_time() - start, 4))
