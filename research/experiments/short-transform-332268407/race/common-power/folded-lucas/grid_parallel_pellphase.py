"""Remove the relative dyadic Gauss phase and test a single-cell prime reader."""

from fractions import Fraction
from time import process_time

from flint import arb, arb_poly, ctx, fmpz

from grid_parallel_pellnormread import WIDTH, M, certified, lift, positions, triangle
from proth_cm58wraplognorm import relative_norm

UNIT = 1 << 61


def reduce_once(poly, size):
    """Reduce degree below 2*size using Y**size = -1."""
    return poly.truncate(size) - poly.right_shift(size)


def reciprocal(poly, size):
    """Substitute Y**(-1) with the negacyclic sign convention."""
    return arb_poly([poly[0]] + [-poly[size - i] for i in range(1, size)])


def phase(size):
    """Relative product of the normalized Gauss sums, using only conductor 8*size."""
    f = 8 * size
    coeffs = []
    power = 1
    for _ in range(size):
        coeffs.append((arb(2 * power) / f).cos_pi())
        power = 3 * power % f
    scale = -(arb(2) / size).sqrt()
    return reduce_once(arb_poly(coeffs).left_shift(size // 4), size) * scale


def scalar(size, q):
    """Analytic scale on small controls, independent of any output coefficient."""
    f = arb(2 * size * q)
    return (f * f.sqrt() / (2 * arb.pi() ** 2)) ** (q // 4)


def normalized(m, size):
    """Apply the exact integer norm followed by the short phase correction."""
    q = 1 << m
    n = size * (q // 4)
    start = process_time()
    v = relative_norm(triangle(n), n, q // 4)
    split = process_time()
    factor = phase(size)
    product = arb_poly(v.coeffs()) * reciprocal(factor, size)
    result = reduce_once(product, size) * (1 / scalar(size, q))
    return factor, result, split - start, process_time() - split


def full_norm(values, size):
    """Take successive products at opposite roots with interval coefficients."""
    width = len(values)
    poly = arb_poly(values)
    while width > size:
        width //= 2
        coeffs = poly.coeffs()
        even, odd = arb_poly(coeffs[::2]), arb_poly(coeffs[1::2])
        poly = reduce_once(even * even - (odd * odd).left_shift(1), width)
    return poly


def check_all(m, size, factor, result):
    """Rebuild both tables independently at conductor f, without V or its scale."""
    f = (2 * size) << m
    gscale = 4 / arb(f).sqrt()
    zscale = (arb.pi() / f) ** 2
    gauss, kernel = [], []
    power = 1
    for _ in range(f // 8):
        x = arb(power) / f
        gauss.append(gscale * (2 * x).cos_pi())
        kernel.append(zscale * (1 / x.sin_pi() ** 2 - 1 / x.cos_pi() ** 2))
        power = (3 * power) % f
    gauss_norm = full_norm(gauss, size)
    kernel_norm = reciprocal(full_norm(kernel, size), size)
    for actual, expected in ((factor, gauss_norm), (result, kernel_norm)):
        for i in range(size):
            error = actual[i] - expected[i]
            assert error.contains(0) and abs(error) < arb(2) ** -80


def score(table, m, size, shift, r):
    """Read the signed coefficient before applying the biased rounding rule."""
    index = (-shift * r) % (2 * size)
    x = table[index % size]
    signed = x if index < size else -x
    word = int(((UNIT << m) * signed + arb(1) / 4).floor().unique_fmpz())
    assert abs(word) < 2**60
    return Fraction(4 * r * r * word, UNIT)


def bounds():
    """Upper bounds on both signed errors, including 1/64 of a word for evaluation."""
    assert M == 332_192_807 and WIDTH == 2**28
    assert (M + 29) % 2 == 0
    assert lift(M, WIDTH) == 146_812_181
    tiny = Fraction(1, 2**200)
    pos = neg = short = Fraction(0)
    for i in range(-64, 65):
        if not i:
            continue
        short += Fraction(1, (3 * i + 1) ** 2)
        if i % 3 == 2:
            continue
        weight = Fraction(9, (4 * i + 3) ** 2)
        if i % 2:
            neg += weight
        else:
            pos += weight
    tail = Fraction(9, 16) * (Fraction(4, 253) + Fraction(4, 259))
    short += (Fraction(1, 191) + Fraction(1, 193)) / 3
    assert short < Fraction(463, 1000)
    perturbation = (4 * WIDTH**2 + 3) * tiny
    for label, ratio, positive, negative in (
        ("long", Fraction(3, 4), pos + tail, neg + tail),
        ("short", Fraction(1, 3), short, short),
    ):
        weight = 4 * (WIDTH * ratio) ** 2 / UNIT
        up = positive / (1 - tiny) ** 2 + weight * Fraction(17, 64) + perturbation
        down = negative / (1 - tiny) ** 2 + weight * Fraction(49, 64) + perturbation
        assert up < Fraction(4996, 10000) and down < Fraction(492, 1000)
        print(label, "upward and downward error bounds", float(up), float(down))


def controls():
    cells = tests = hits = 0
    distinct = {}
    worst = Fraction(0)
    norm_seconds = correction_seconds = direct_seconds = read_seconds = 0
    for m in (5, 7, 9, 11, 13):
        for b in range(4, min(8, m - 1, 19 - m) + 1, 2):
            size = 1 << b
            shift = lift(m, size)
            factor, table, raw, correction = normalized(m, size)
            norm_seconds += raw
            correction_seconds += correction
            check_all(m, size, factor, table)
            cells += size
            rows = list(positions(size))
            start = process_time()
            predictions = [score(table, m, size, shift, r) for r in rows]
            read_seconds += process_time() - start
            start = process_time()
            direct = [certified(1 << m, r) for r in rows]
            direct_seconds += process_time() - start
            labels = [abs(1 + (r << m)) for r in rows]
            exact = [int(fmpz(label).is_prime()) for label in labels]
            assert [round(s) for s in predictions] == exact == direct
            distinct.update(zip(labels, exact, strict=True))
            tests += len(rows)
            hits += sum(exact)
            worst = max(worst, max(abs(s - y) for s, y in zip(predictions, exact, strict=True)))
            print("Exponent, width, labels, primes", m, size, len(rows), sum(exact))
    assert (cells, tests, hits) == (848, 609, 173)
    assert (len(distinct), sum(distinct.values())) == (367, 109)
    print("Cells per table, decisions, primes, worst error", cells, tests, hits, float(worst))
    print("Distinct labels and primes", len(distinct), sum(distinct.values()))
    print(
        "CPU s for V, correction, reading, direct",
        norm_seconds,
        correction_seconds,
        read_seconds,
        direct_seconds,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.prec = 200
    ctx.threads = 1
    bounds()
    controls()
