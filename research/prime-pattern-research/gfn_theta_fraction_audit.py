"""Exact integer checks of truncated, two-probe fractional tags."""

from math import gcd
from random import Random


B = 1 << 29
MASK = B - 1
LOW32 = (1 << 32) - 1
WIDTHS = (26, 27, 28, 29)


def digits(value, count):
    return [(value >> (29 * i)) & MASK for i in range(count)]


def tail(left, right):
    """Return the sum of diagonals zero and one, independently via prefixes."""
    return ((left % (B * B)) * (right % (B * B))
            - (left // B % B) * (right // B % B) * B * B)


def preweight(x, p):
    a, c = digits(x, 3), digits(p, 7)
    carry = 0
    weight = 0
    for diagonal in range(2, 7):
        total = carry + sum(a[i] * c[diagonal - i] for i in range(3))
        assert 0 <= total < 1 << 60
        carry = total >> 29
        if diagonal > 2:
            weight += (total & MASK) << (29 * (diagonal - 3))
    weight = (weight + 2) % B**4
    assert weight == ((x * p - tail(x, p)) // B**3 + 2) % B**4
    return weight


def packed_cross(a, c, bits):
    shift = 29 - bits
    gap = 2 * bits + 1
    a0, a1 = a[0] >> shift, a[1] >> shift
    c0, c1 = c[0] >> shift, c[1] >> shift
    left = a0 | (a1 << gap)
    right = c0 | (c1 << gap)
    low = (left * right) & LOW32
    cross = (low >> gap) & ((1 << gap) - 1)
    assert cross == a0 * c1 + a1 * c0
    return cross << (29 - 2 * bits)


def tags(x, y, q, scale):
    v = preweight(x, (scale * B**7) // q)
    a, c = digits(v, 4), digits(y, 3)
    full = sum(a[2 - i] * c[i] for i in range(3))
    low = sum((a[3 - i] * c[i]) & LOW32 for i in range(3)) & MASK
    numerator = full + (low << 29)
    exact = (v * y - tail(v, y)) // B**2
    assert (numerator - exact) % B**2 == 0
    top = (a[0] & a[1] & c[0] & c[1]) & (B >> 1)
    biases = (3 * B, 7 * B // 4 + top,
              3 * B // 4 + packed_cross(a, c, 3),
              B // 4 + packed_cross(a, c, 6))
    result = []
    for bits, bias in zip(WIDTHS, biases, strict=True):
        width = B >> bits
        value = numerator + bias
        assert 0 <= value < 1 << 61
        error = (q * value - B**2 * scale * x * y) % (q * B**2)
        assert 0 < 2 * error < q * B * width
        result.append((value >> (58 - bits)) % (1 << bits))
    control = ((numerator + 3 * B) >> 31) % (1 << 27)

    signs = ((a[0] ^ c[1]) >> 28) + ((a[1] ^ c[0]) >> 28)
    digit_sum = a[0] + a[1] + c[0] + c[1]
    xor_value = numerator + (digit_sum >> 1) + (1 - signs) * (B >> 2)
    assert 0 <= digit_sum < 1 << 31 and 0 <= xor_value < 1 << 61
    error = (q * xor_value - B**2 * scale * x * y) % (q * B**2)
    assert 0 < error < q * B
    return result, control, (xor_value >> 29) & MASK


def unit(rng, q):
    while True:
        value = rng.randrange(1, q)
        if gcd(value, q) == 1:
            return value


def pairs(moduli, size, rng):
    for q in moduli:
        for index in range(size):
            scale = (0, 1, q - 1)[index] if index < 3 else rng.randrange(q)
            x, y = unit(rng, q), unit(rng, q)
            other_y = unit(rng, q) if index % 2 else y
            other_x = (-x * y * pow(other_y, -1, q)) % q
            assert (x * y + other_x * other_y) % q == 0
            yield q, scale, x, y, other_x, other_y


def run():
    moduli = [12089258196146291830947841, 16924961474604808512995329]
    moduli.extend((1 << w) - (1 << 24) + 1 for w in (40, 52, 64, 78, 84))
    zeros = [0] * len(WIDTHS)
    lost = 0
    for case in pairs(moduli, 512, Random(202612213107)):
        q, scale, x, y, other_x, other_y = case
        left, naive_left, _ = tags(x, y, q, scale)
        right, naive_right, _ = tags(other_x, other_y, q, scale)
        for i, bits in enumerate(WIDTHS):
            residue = (left[i] + right[i]) % (1 << bits)
            assert residue in (0, (1 << bits) - 1)
            zeros[i] += residue == 0
        control = (naive_left + naive_right) % (1 << 27)
        if control not in (0, (1 << 27) - 1):
            if not lost:
                print("First failed 27-bit bias-3 control, q S X Y X' Y' residue",
                      *case, control)
            lost += 1
    total = len(moduli) * 512
    assert lost and all(0 < n < total for n in zeros)
    print("Pairs, failed controls", total, lost)
    for bits, n in zip(WIDTHS, zeros, strict=True):
        print("Bits, zero, minus one", bits, n, total - n)

    fresh = [(1 << w) - (3 << 24) + 1 for w in (43, 59, 81, 84)]
    xor_zeros = lost = 0
    for case in pairs(fresh, 256, Random(202612213108)):
        q, scale, x, y, other_x, other_y = case
        left, _, xor_left = tags(x, y, q, scale)
        right, _, xor_right = tags(other_x, other_y, q, scale)
        assert (left[2] + right[2]) % (1 << 28) in (0, (1 << 28) - 1)
        residue = ((xor_left >> 1) + (xor_right >> 1)) % (1 << 28)
        assert residue in (0, (1 << 28) - 1)
        xor_zeros += residue == 0
        control = (xor_left + xor_right) & MASK
        if control not in (0, MASK):
            if not lost:
                print("First failed 29-bit XOR control, q S X Y X' Y' residue",
                      *case, control)
            lost += 1
    print("XOR 28 zero, minus one, failed XOR 29", xor_zeros,
          len(fresh) * 256 - xor_zeros, lost)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic assertions")
    run()
