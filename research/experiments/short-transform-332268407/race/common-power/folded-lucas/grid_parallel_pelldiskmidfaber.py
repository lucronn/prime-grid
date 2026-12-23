"""Check the midpoint Faber expansion, Hecke trace and prefix recurrence bounds."""

from math import gcd, isqrt
from time import process_time

from flint import ctx, nmod_poly

from grid_parallel_pelldisklog import series, square_series, theta, triangular_series
from grid_parallel_pelldisklowlog import ONE, T, direct_masks, scalar_tower
from grid_parallel_pelldiskmid import M
from grid_parallel_pelldiskmidseries import primary


def hecke(limit):
    """Build Faber polynomials from powers of Delta, then expand at positive indices."""
    width = 2 * limit + 1
    delta = series((i * i for i in range(1, isqrt(limit) + 1, 2)), limit + 1)
    unit = triangular_series(width).pow_trunc(8, width).inverse_series_trunc(width)
    inverse = triangular_series(limit**2 // 8 + 2).inverse_series_trunc(
        limit**2 // 8 + 2
    )
    powers = [ONE]
    shifts = [ONE]
    for _ in range(limit):
        powers.append(powers[-1].mul_low(delta, limit + 1))
        shifts.append(shifts[-1].mul_low(unit, width))
    checked = active = 0
    for m in range(1, limit + 1, 2):
        expansion = nmod_poly([], 2)
        for e in range(1, m + 1, 2):
            if powers[e][m]:
                expansion += shifts[e].left_shift(m - e).truncate(width)
        assert expansion.truncate(m + 1) == ONE
        for n in range(1, limit + 1, 2):
            common = gcd(m, n)
            bit = 0
            for d in range(1, common + 1, 2):
                if common % d == 0:
                    index = m * n // (d * d)
                    if index % 8 == 7:
                        bit ^= int(inverse[(index + 1) // 8])
            assert int(expansion[m + n]) == bit
            checked += 1
            active += bit
    print("Odd Faber/Hecke checks, nonzero", checked, active)


def laurent(k, e, exponents, reciprocal):
    """Shift the Laurent expansion by z^(8Ke−1) and return it in x=z^8."""
    length = k * e + 1
    value = nmod_poly([], 2)
    for degree in exponents:
        scale = 1
        while scale < k * degree:
            r = k * degree - scale
            # J^(8r−1) = z^(1−8r) / psi(z^8)^(8r−1).
            power = reciprocal.pow_trunc(8 * r - 1, r + 1)
            value += power.left_shift(length - 1 - r)
            scale *= 4
        assert scale != k * degree
    return value


def reduced(q, width):
    """Check bare and normalized signs independently against direct circle parities."""
    assert q % 2 == 0 and q >= 4
    k = 1 << (q - 3)
    length = 1 << (k * (4 * width + 1)).bit_length()
    _, tower = scalar_tower(length)
    psi = tower[0]
    inverse = psi.inverse_series_trunc(length)
    f = series((4**i for i in range(isqrt(length - 1).bit_length())), length)
    a = f.mul_low(psi, length)
    reciprocal = triangular_series(length).inverse_series_trunc(length)
    circles = nmod_poly([v.bit_count() % 2 for v in direct_masks(length)], 2)
    assert circles.mul_low(reciprocal, length) == square_series(length)
    expected = primary(q, width)
    differences = checks = 0
    example = None
    for j in range(1, width):
        bare = paired = 0
        for sign, normalizer in ((1, psi), (-1, inverse)):
            e = 4 * j + sign
            index = k * e
            shifted = a.mul_low(normalizer.pow_trunc(8 * k, index + 1), index + 1)
            bare ^= int(a[index])
            paired ^= int(shifted[index])
            degrees = [e - 8 * i for i in range(1 + e // 8) if normalizer[i]]
            for terms, answer in (([e], a[index]), (degrees, shifted[index])):
                row = laurent(k, e, terms, reciprocal)
                # The compressed principal coefficients multiply c(8m−1).
                faber = (
                    sum(
                        int(row[index - m]) * int(reciprocal[m])
                        for m in range(1, index + 1)
                    )
                    & 1
                )
                assert faber == int(row[index]) == int(answer)
                checks += 1
            # The normalized sign uses (1/psi)^(4j) on the stride-8K labels.
            weights = reciprocal.pow_trunc(4 * j, e // 8 + 1)
            bit = (
                sum(
                    int(weights[h]) * int(circles[index - 8 * k * h])
                    for h in range(e // 8 + 1)
                )
                & 1
            )
            assert bit == int(shifted[index])
        assert paired == int(expected[j])
        if bare != paired:
            differences += 1
            if example is None:
                example = j, bare, paired
    print(
        "q, Laurent sign checks, changed XORs, first (j, bare, paired)",
        q,
        checks,
        differences,
        example,
    )


def order(poly, length):
    """Berlekamp–Massey on the first length binary coefficients."""
    history = degree = 0
    connection = previous = age = 1
    for i in range(length):
        history = (history << 1) | int(poly[i])
        if (history & connection).bit_count() % 2:
            updated = connection ^ (previous << age)
            if 2 * degree <= i:
                degree = i + 1 - degree
                previous = connection
                age = 0
            connection = updated
        age += 1
    denominator = nmod_poly([(connection >> i) & 1 for i in range(degree + 1)], 2)
    assert denominator.degree() <= degree
    assert poly.mul_low(denominator, length).degree() < degree
    return degree


def recurrence(length, q):
    _, tower = scalar_tower(length)
    psi = tower[0]
    inverse = psi.inverse_series_trunc(length)
    f = series((4**i for i in range(isqrt(length - 1).bit_length())), length)
    a = f.mul_low(psi, length)
    b = 1 << q
    aligned = a.mul_low(
        psi.pow_trunc(b, length) + inverse.pow_trunc(b, length).left_shift(b // 4),
        length,
    )
    w = theta(psi).mul_low(inverse, length)
    assert w.pow_trunc(2, length) + w == T
    y = (1 + f).pow_trunc(3, length)
    assert y.mul_low((1 + y).pow_trunc(3, length), length) == T**3
    assert theta(a) == y.mul_low(a, length)
    assert theta(aligned) == y.mul_low(aligned, length)
    reciprocal = triangular_series(length).inverse_series_trunc(length)
    orders = []
    for poly, slope, offset in (
        (reciprocal, 10, 1),
        (psi, 4, 1),
        (a, 8, 4),
        (aligned, 8, 4),
    ):
        d = order(poly, length)
        assert length <= slope * d + offset
        orders.append(d)
    print("Length, orders for reciprocal, Psi, A, aligned", length, *orders)


def prize():
    assert M == 332_192_808 and M % 2 == 0
    # Three consecutive odd u have at most one multiple of 17.
    assert 17 * 3**2 < 16**2 and M // 2 - 4 == 166_096_400
    for j in (134_201_400, 134_135_864):
        smallest = 4 * j - 1
        # N = K*smallest + 1. The bounds apply before any dyadic section.
        assert smallest > 1 << 28 and M - 3 + 28 - 3 == 332_192_830
        assert smallest > 10 * (1 << 25) and M - 3 + 25 == 332_192_830
        print("j, bare and normalized recurrence order exceeds 2^", j, M + 22)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = process_time()
    prize()
    hecke(127)
    for q in (4, 6, 8):
        reduced(q, 9)
    for length in (256, 1024, 4096, 16384):
        recurrence(length, 6)
    print("CPU seconds", process_time() - start)
