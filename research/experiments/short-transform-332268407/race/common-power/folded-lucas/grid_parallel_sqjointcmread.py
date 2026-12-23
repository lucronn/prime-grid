"""Fixed weighted-theta coefficients, inert decimation and finite digit-split tests."""

from fractions import Fraction
from math import gcd, isqrt, prod
from time import process_time

from flint import ctx, nmod_mat, nmod_poly


LEVEL = 576
ETA = ((24, 1), (48, 2), (96, -1), (192, 2))
CHI12 = {1: 1, 5: -1, 7: -1, 11: 1}


def modular_data():
    assert sum(r for d, r in ETA) == 4
    assert sum(d*r for d, r in ETA) == 24 * 17
    assert sum(LEVEL//d * r for d, r in ETA) % 24 == 0
    assert prod(Fraction(d)**r for d, r in ETA) == 4608**2
    orders = []
    for c in range(1, LEVEL + 1):
        if LEVEL % c:
            continue
        total = sum(Fraction(r * gcd(c, d)**2, d) for d, r in ETA)
        order = total * Fraction(LEVEL, 24 * gcd(c*c, LEVEL))
        assert order.denominator == 1 and order > 0
        orders.append(int(order))
    print("Cusp denominators, minimum and maximum orders", len(orders), min(orders), max(orders))


def circle_values(length):
    """Independent weighted enumeration. Index j corresponds to n=17+24j."""
    largest = 17 + 24 * (length - 1)
    values = [0] * length
    for x in range(1, isqrt(largest) + 1, 2):
        if x % 3 == 0:
            continue
        sign = CHI12[x % 12]
        start = (x*x - 1)//24
        for y in range(4, isqrt(largest - x*x) + 1, 4):
            if y % 3:
                j = start + (y*y - 16)//24
                values[j] += sign * (1 if y % 3 == 1 else -1) * (y//4)
    return values


def euler(stride, length, modulus):
    entries = [0]*length
    radius = isqrt(length)
    for j in range(-radius, radius + 1):
        index = stride * j * (3*j - 1)//2
        if index < length:
            entries[index] = 1 if j % 2 == 0 else -1
    return nmod_poly(entries, modulus)


def eta_values(length, modulus):
    result = euler(1, length, modulus)
    for stride in (2, 8):
        series = euler(stride, length, modulus)
        result = result.mul_low(series.mul_low(series, length), length)
    inverse = euler(4, length, modulus).inverse_series_trunc(length)
    return result.mul_low(inverse, length)


def inert_sections(values):
    maximum = 17 + 24 * (len(values) - 1)
    trials = 0
    for q in (7, 11, 19, 23, 31, 43, 47, 59, 67, 71, 79, 83, 103, 107, 127, 131):
        scalar = CHI12[q % 12] * (1 if q % 3 == 1 else -1) * q
        for n in range(17 + 24 * (-17 * pow(24, -1, q) % q), maximum + 1, 24*q):
            expected = 0
            if n % (q*q) == 0:
                expected = scalar * values[(n//(q*q) - 17)//24]
            assert values[(n-17)//24] == expected
            trials += 1
        assert 41*q*q <= maximum
        run = [values[(17*q*q-17)//24 + q*i] for i in range(q+1)]
        assert run[0] == scalar and run[-1] == -scalar and not any(run[1:-1])
    print("Inert stride identities", trials)


def sections(values, modulus):
    checks = 0
    for stride in (1, 2, 4, 8, 16):
        for width in (2, 4, 8, 16, 32, 64, 128):
            if 2*stride*width**2 > len(values) or width*(width-1) >= modulus-1:
                continue
            for start in range(stride):
                block = values[start::stride]
                rows = [block[i:i+width] for i in range(0, 2*width**2, width)]
                matrix = nmod_mat(rows, modulus)
                assert matrix.rank() == width
                checks += 1
    print("Modulus and full-rank binary splits", modulus, checks)


def bounds():
    p_bits = 136_279_841
    n_bits = 332_192_812
    for fixed, free in ((0, 11_926_624), (10_000_000, 5_926_624)):
        assert 2*free < p_bits - 1
        assert 2*p_bits + 3*fixed + 5*free + 10 <= n_bits
        print("Fixed low bits and log2 rank", fixed, free)
    assert 2*82_589_933 + 6 < n_bits
    assert 2*(p_bits + 29_816_566 + 26) + 1 < 3*(p_bits - 1)
    for bits in range(1, 13):
        period = 24 * 2**bits
        assert len({17*pow(121, i, period) % period for i in range(2**bits)}) == 2**bits


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    started = process_time()
    modular_data()
    bounds()
    values = circle_values(32_768)
    inert_sections(values)
    for prime in (127, 8191, 2**31 - 1):
        eta = eta_values(len(values), prime)
        assert all(int(eta[i]) == v % prime for i, v in enumerate(values))
        sections(values, prime)
    print("Checked coefficients per prime", len(values))
    print("CPU seconds", process_time() - started)
