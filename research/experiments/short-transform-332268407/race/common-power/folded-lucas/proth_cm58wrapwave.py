"""Large prime-order waves in an initial block of the reciprocal partition sum."""

from hashlib import sha256
from math import prod
from time import process_time

from flint import ctx, fmpz, nmod_poly as Poly

M = 332_192_807
FIRST = 3073
SIZE = 1 << 26


def rotate(word, shift, width, mask):
    shift %= width
    return ((word << shift) & mask) | (word >> (width - shift))


def geometric(word, stride, count, width):
    """Multiply by the first count terms of a geometric sum modulo 1+X^width."""
    mask = (1 << width) - 1
    result = 0
    while count:
        if count & 1:
            result = word ^ rotate(result, stride, width, mask)
        count >>= 1
        if count:
            word ^= rotate(word, stride, width, mask)
            stride = (2 * stride) % width
    return result


def divide(word, step, p, width):
    """Invert 1+X^step on the primitive component, where X^step has order p."""
    mask = (1 << width) - 1
    inverse = geometric(word, 2 * step, (p - 1) // 2, width)
    result = rotate(inverse, step, width, mask)
    assert result ^ rotate(result, step, width, mask) == word
    return result


def waves(p, stop):
    """The primitive p parts, as numerator words over 1+X^p or 1+X^(2p)."""
    assert p >= 5 and p <= stop < 2 * p - 3
    yield p - 3, divide(1 ^ (1 << 4), 3, p, p)
    mask = (1 << (2 * p)) - 1
    double = divide(1 ^ (1 << 2), 6, p, 2 * p)
    for j in range(2, p):
        double ^= rotate(double, j, 2 * p, mask)
    double ^= rotate(double, p + 3, 2 * p, mask)
    yield p, double
    prefix = (1 << p) - 2
    for s in range(1, stop - p + 1):
        if s >= 2:
            prefix = divide(prefix, s, p, p)
        term = divide(prefix, s, p, p)
        yield p + s, divide(term, s + 3, p, p)


def term(p, r, n, word):
    """XOR the oriented progression ending at m=(n-5)/4."""
    width = 2 * p if r == p else p
    end = (n - 5) // 4
    index = end * n - 1 - r * (r + 5) // 2
    count = end - r // 4
    if count < 0:
        index -= count * (n + r)
    value = geometric(word, n + r, abs(count), width)
    return (value >> (index % width)) & 1


def slow_wave(p, r):
    """Independently invert the unshortened product modulo the cyclotomic power."""
    one = Poly([1], 2)
    x = Poly([0, 1], 2)
    e = 2 if r == p else 1
    modulus = Poly([1] * p, 2)**e
    body = one + x**e
    for j in [*range(2, r + 1), r, r + 3]:
        if j != p:
            body = (body * (one + x**j)) % modulus
    gcd, inv, _ = body.xgcd(modulus)
    assert gcd == one
    poly = (inv % modulus) * (one + x**e)
    return sum(int(bit) << j for j, bit in enumerate(poly.coeffs()))


def slow_term(p, r, n, word):
    width = 2 * p if r == p else p
    lower = r // 4 + 1
    upper = (n - 5) // 4 + 1
    total = 0
    for m in range(min(lower, upper), max(lower, upper)):
        index = ((4 * m - r) * (n + r) - (r + 1) * (r + 4)) // 4
        total ^= (word >> (index % width)) & 1
    return total


def control():
    checked = total = 0
    for p in range(5, 68, 2):
        if not fmpz(p).is_prime():
            continue
        rows = list(waves(p, 2 * p - 4))
        for r, word in rows:
            assert slow_wave(p, r) == word
            checked += 1
        for n in range(1, 8 * p, 4):
            delta = 0
            for r, word in rows:
                value = term(p, r, n, word)
                assert slow_term(p, r, n, word) == value
                change = term(p, r, n + 4 * p, word) ^ value
                assert r == p or change == 0
                delta ^= change
                total += 1
            if n % p:
                lower = p // 4 + 1
                upper = (n - 5) // 4 + 1
                expected = sum((m * n % p) % 3 == -p % 3
                               for m in range(min(lower, upper), max(lower, upper)))
                assert delta == expected % 2
    print("independent wave, term checks", checked, total)


def value(p, rows, i):
    n = 1 + 8 * ((29 * pow(2, M - 3, p) * (FIRST + 6 * i)**2) % p)
    return sum(term(p, r, n, word) for r, word in rows) & 1


def audit(stop):
    result = []
    digest = sha256()
    for p in range(1 + (stop + 3) // 2, stop + 1):
        if not fmpz(p).is_prime():
            continue
        rows = list(waves(p, stop))
        base = 4 * (p // 4) + 5
        probe = p + (6 if p % 4 == 3 else 16)
        assert p > 44
        for n, expected in ((base, 0), (probe, 1)):
            double = rows[1][1]
            assert term(p, p, n, double) ^ term(p, p, n + 4 * p, double) == expected
        if p % 12 == 1:
            first = rows[0][1]
            assert term(p, p - 3, p + 4, first) == 1
            assert term(p, p - 3, p + 8, first) == 0
        initial = value(p, rows, 0)
        other = next(i for i in range(1, p) if value(p, rows, i) != initial)
        result.append((p, other))
        digest.update(p.to_bytes(4, "little") + bytes([initial]) + other.to_bytes(4, "little"))
    factors = [p for p, _ in result]
    cost = sum(range(1, stop + 4, 2))
    assert sum(factors) + cost < SIZE
    print("stop, primes, sum, product bits, digit budget", stop, len(factors),
          sum(factors), prod(factors).bit_length(), cost)
    print("max witness, sha256", max(result, key=lambda item: item[1]), digest.hexdigest())


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    control()
    middle = process_time()
    audit(2048)
    print("CPU controls, evaluation", middle - start, process_time() - middle)
