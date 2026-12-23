"""Finite coefficient witnesses for the binary sections of the determinant-58 product."""

from fractions import Fraction
from math import gcd, isqrt, prod
from time import process_time

U = 166_096_403
INPUT_BITS = 2 * U + 21
LAST_SECTION = 41_524_088
ALL_CHAIN = (3, 7, 43, 337, 431, 863)
EVEN_CHAIN = (5, 11, 23, 41, 89, 277)


def inert(p):
    return (
        all(p % q for q in range(2, isqrt(p) + 1))
        and pow(-58, (p - 1) // 2, p) == p - 1
    )


def valuation(n, p):
    assert n > 0
    result = 0
    while n % p == 0:
        result += 1
        n //= p
    return result


def root(value, modulus):
    """Odd square root equal to 1 modulo 4 at a dyadic modulus."""
    assert value % 8 == 1 and modulus >= 8 and modulus & (modulus - 1) == 0
    r = 1
    for j in range(3, modulus.bit_length() - 1):
        if (r * r - value) >> j & 1:
            r += 1 << (j - 1)
    assert (r * r - value) % modulus == 0
    return r


def witness(multiplier, period, residue):
    """Return N with 1+232N = 233a² and N = residue modulo period."""
    assert multiplier % 29 == 16 and multiplier % 233
    modulus = 8 * period
    value = (1 + 232 * residue) * pow(233 * multiplier**2, -1, modulus)
    c = root(value, modulus)
    y = 2 if c % 8 == 5 else 4
    x = root(c - y**2, modulus)
    x += modulus * (((8 // y - x) * pow(modulus, -1, 29)) % 29)
    for _ in range(3):
        if (x**2 + y**2) % 233:
            break
        x += 29 * modulus
    c = x**2 + y**2
    assert gcd(x, y) == 1 and c < (1 << 20) * period**2
    a = multiplier * c
    assert a % 233 and a % 29 == 1
    n, rem = divmod(233 * a**2 - 1, 232)
    assert rem == 0 and n % period == residue
    return n


def chains():
    assert 3073**2 > 1 << 23
    assert 8 * LAST_SECTION + 123 <= INPUT_BITS
    for step, chain, extra in ((1, ALL_CHAIN, 3), (2, EVEN_CHAIN, 19)):
        multiplier = extra * prod(chain)
        assert inert(extra)
        assert multiplier < 1 << (39 if step == 1 else 35)
        previous = step
        for p in chain:
            assert inert(p) and pow(4, previous, p) == 1
            assert pow(4, previous, p * p) != 1
            previous *= p
        assert previous > U
        samples = range(0, 32 * step, step)
        off_diagonal = 0
        for k in samples:
            scale = 4**k
            period = scale if step == 1 else 8 * scale
            n = witness(multiplier, period, 0 if step == 1 else scale) // scale
            if step == 2:
                assert n % 24 == 1
            for h in samples:
                if h != k:
                    m = 1 + 232 * 4**h * n
                    assert any(valuation(m, p) == 1 for p in chain)
                    off_diagonal += 1
        print("U4 step, multiplier, chain end, off-diagonal checks, rank floor",
              step, multiplier, previous, off_diagonal, 1 + LAST_SECTION // step)


def log_interval(x):
    """Bound log x by its positive atanh series and a geometric remainder."""
    t = (x - 1) / (x + 1)
    assert 0 < t < 1
    lo = 2 * sum(t**j / j for j in range(1, 26, 2))
    return lo, lo + 2 * t**27 / (27 * (1 - t**2))


def offset_ranks():
    low2, high2 = log_interval(Fraction(2))
    low54, high54 = log_interval(Fraction(5, 4))
    for initial, h, digits in ((0, 33_219_270, 14_306_760),
                                (20_000_000, 17_219_270, 7_415_935)):
        assert 8 * initial + 10 * h + 124 <= INPUT_BITS
        assert digits * (2 * low2 + low54) > (h - 3) * high2
        assert digits * (2 * high2 + high54) < h * low2
        assert 5**13 < 1 << 31
        assert pow(5, 4, 29) == 16 and pow(5, 14, 29) == 1
        print("initial U4 steps, h, digits, strict log2 rank floor", initial, h, digits, h - 3)

    for initial in (0, 5):
        scale = 4**initial
        for digits in range(1, 4):
            h = (5**digits).bit_length()
            period = 32 * 4**h
            exponent = digits + (4 - digits) % 14
            offsets = [1]
            for j in range(digits):
                offsets = [r + 120 * d * 25**j for r in offsets for d in range(5)]
            assert len(set(offsets)) == 5**digits and max(offsets) < period
            for r in offsets:
                n = witness(5**exponent, scale * period, scale * r) // scale
                for s in offsets:
                    height = n - r + s
                    assert height % 24 == 1
                    if r != s:
                        m = 1 + 232 * scale * height
                        assert valuation(m, 5) == valuation(abs(s - r), 5)
                        assert valuation(m, 5) % 2 == 1
    print("offset pairs", 2 * sum(25**j for j in range(1, 4)))


def layers(n):
    """Direct product coefficients by scanning all exponents a(29a+1)/2."""
    bound = isqrt(1 + 232 * n)
    counts = {}
    for a in range(-((bound + 1) // 58), (bound - 1) // 58 + 1):
        value = n - a * (29 * a + 1) // 2
        j = isqrt(value)
        if j and j * j == value:
            t = valuation(j, 2)
            counts[t] = counts.get(t, 0) + 1
    return counts


def direct_offset_check():
    # These smaller primitive sums were found by scanning a = 5(x²+y²).
    pairs = ((291, 130), (170, 93), (349, 14), (173, 98), (66, 29))
    diagonal = []
    for i, (x, y) in enumerate(pairs):
        assert gcd(x, y) == 1
        a = 5 * (x**2 + y**2)
        assert a % 233 and a % 29 in (1, 28)
        n, rem = divmod(233 * a**2 - 1, 232)
        assert rem == 0 and n % 512 == 1 + 120 * i
        for j in range(5):
            value = n + 120 * (j - i)
            assert value % 24 == 1
            counts = layers(value)
            if i == j:
                assert set(counts) == {0} and counts[0] % 2 == 1
                diagonal.append(counts[0])
            else:
                assert not counts
    print("direct 5x5 diagonal counts", diagonal)


def rank(rows):
    basis = {}
    for row in rows:
        while row:
            pivot = row.bit_length() - 1
            if pivot not in basis:
                basis[pivot] = row
                break
            row ^= basis[pivot]
    return len(basis)


def square_checks():
    rows = {1: [], 3: []}
    for k in range(1, 11):
        words = {depth: 0 for depth in rows}
        for i in range(24):
            s = 1 + 6 * i
            counts = layers(4**k * s**2)
            for depth in words:
                bit = sum(count for t, count in counts.items() if t < depth) % 2
                words[depth] |= bit << i
        for depth in rows:
            if k >= depth:
                rows[depth].append(words[depth])
    for depth, vectors in rows.items():
        print("actual squares, H, rows, columns, rank", depth, len(vectors), 24, rank(vectors))


if __name__ == "__main__":
    start = process_time()
    chains()
    offset_ranks()
    direct_offset_check()
    square_checks()
    print("CPU seconds", round(process_time() - start, 4))
