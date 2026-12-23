"""Test the stationary filtered theta quotient by direct binary series arithmetic."""

from math import isqrt
from time import process_time

from flint import ctx

from proth_eta import COUNT, EXPONENT


def numerator(level, limit, filtered=True):
    """Pack F[1 + 2 M r] for r <= limit by matching the two square residues."""
    stride = 2 << level
    radius = isqrt(1 + stride * limit)
    evens = {}
    for y in range(4, radius + 1, 4):
        if filtered and y % 3 == 0:
            continue
        degree, residue = divmod(y * y, stride)
        evens[residue] = evens.get(residue, 0) ^ (1 << degree)

    pairs = 0
    for x in range(1, radius + 1, 2):
        if filtered and x % 3 == 0:
            continue
        degree, residue = divmod(x * x, stride)
        carry = int(residue > 1)
        pairs ^= evens.get((1 - residue) % stride, 0) << (degree + carry)
    return pairs & ((1 << (limit + 1)) - 1)


def quotient(level, limit, filtered=True):
    """Invert the denominator by D(Q)^(-1) = D(Q) D(Q²) D(Q⁴) ... in F2."""
    series = numerator(level, limit, filtered)
    half = 1 << (level - 1)
    indices = []
    i = 1
    while half * i * i - i <= limit:
        indices.extend((half * i * i - i, half * i * i + i))
        i += 1
    mask = (1 << (limit + 1)) - 1
    scale = 1
    while scale * (half - 1) <= limit:
        before = series
        for index in indices:
            shift = scale * index
            if shift > limit:
                break
            series ^= before << shift
        series &= mask
        scale *= 2
    return series


def lambert(level, height):
    """Set of positive indices with odd multiplicity in the Lambert sum."""
    modulus = 1 << level
    odd = set()
    for least in (modulus // 2 - 1, modulus // 2 + 1):
        for divisor in range(least, height + 1, modulus):
            odd.symmetric_difference_update(range(divisor, height + 1, divisor))
    return odd


def compare():
    height = 127
    count = 0
    ones = 0
    for level in (2, 3, 4):
        bound = level + (1 << (level - 1))
        limit = height << (bound + 1)
        series = quotient(level, limit)
        stable = lambert(level, height)
        for steps in range(bound - 4, bound + 2):
            # C^steps of the projection onto 2M modulo 3.
            residue = pow(2, level + 1 - steps, 3)
            indices = range(residue, height + 1, 3)
            actual = {h for h in indices if (series >> (h << steps)) & 1}
            expected = stable.intersection(indices)
            errors = len(actual ^ expected)
            print("Level, sections, comparisons, expected ones, errors",
                  level, steps, len(indices), len(expected), errors)
            if steps >= bound:
                assert actual == expected
                count += len(indices)
                ones += len(expected)
            if level == 4 and steps == 8:
                assert errors > 0
    print("Checks at or beyond the bound, set bits", count, ones)
    # The unrestricted numerator gives a different intermediate quotient.
    plain = quotient(4, 5 << 12, filtered=False)
    assert all((plain >> (h << 12)) & 1 for h in (2, 5))
    assert all(((series >> (h << 12)) & 1) == 0 for h in (2, 5))


def check_cusps():
    checks = 0
    for level in range(2, 14):
        modulus = 1 << level
        period = 2 * modulus
        inverse = pow(3, -1, period)
        for c in range(1, modulus, 2):
            a = min(c, modulus - c)
            third = c * inverse % period
            third = min(third, period - third)
            folds = (c > modulus // 2) ^ (third > modulus // 2)
            assert folds == (a % 3 != 0)
            checks += 1
    print("Cusp fold comparisons", checks)


def target():
    final = EXPONENT - 1
    height = 2 + 3 * (COUNT - 1)
    assert final % 2 == 0 and height == 201_326_591
    for level in (27, 28, 29, 30):
        slack = final - level - (level + (1 << (level - 1)))
        print("Level, margin in sections", level, slack)
        if level == 30:
            assert slack < 0
            continue
        assert slack >= 0
        hits = sorted(h for h in lambert(level, height) if h % 3 == 2)
        print("Contributing multipliers", hits)
        if level == 27:
            assert hits == [67_108_865, 201_326_591]
            for h, divisor in zip(hits, (7, 13)):
                assert (1 + h * pow(2, EXPONENT, divisor)) % divisor == 0
        else:
            assert hits == []


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    compare()
    check_cusps()
    target()
    print("CPU seconds", round(process_time() - start, 4))
