"""Exact sparse distances for widening the two prime-search carry alarms."""

from collections import Counter
from itertools import combinations_with_replacement
from math import isqrt
from random import Random


N = 1 << 21
LARGEST = 65_536
# Retained root, selected width and sibling, and the earlier five-term control.
CASES = {
    1_102_053_377: (884_896_390, 1024, 1_094_777_230, 851_174_549, (0, 3, 243, 623, -185)),
    1_092_616_193: (239_571_712, 2048, 739_683_781, 709_935_240, (0, 1, 19, 1399, -1660)),
}


def wide_root(q, width, base_width, base_t, variant=0):
    """Pick consecutive lifts of base_t, starting at the least odd exponent of omega."""
    assert width >= base_width and width % base_width == 0
    assert width & (width - 1) == 0 and (q - 1) % (2 * width) == 0
    m = width // base_width
    assert 0 <= variant < m and pow(base_t, base_width, q) == q - 1
    omega = pow(3, (q - 1) // (2 * width), q)
    assert pow(omega, width, q) == q - 1
    j = next(k for k in range(1, 2 * base_width, 2) if pow(omega, m * k, q) == base_t)
    t = pow(omega, j * (1 + 2 * base_width * variant), q)
    assert pow(t, m, q) == base_t and pow(t, width, q) == q - 1
    return t


def coefficients(exponents, width):
    """Accept repeated unsigned exponents modulo 2w and combine opposite signs."""
    terms = Counter()
    for j in exponents:
        turns, pos = divmod(j, width)
        terms[pos] += (-1)**turns
    return {i: x for i, x in terms.items() if x}


def check_alias(exponents, q, width, roots):
    row = coefficients(exponents, width)
    assert sum(map(abs, row.values())) == len(exponents)
    for t in roots:
        assert sum(x * pow(t, i, q) for i, x in row.items()) % q == 0


def inherited(q, width, t):
    """Transport the published weight-five witness to the requested root."""
    _, base_width, _, original, signed = CASES[q]
    m = width // base_width
    rotation = next(k for k in range(1, 2 * base_width, 2)
                    if pow(t, k * m, q) == original)
    return tuple((rotation * m * abs(i) + (width if i < 0 else 0)) % (2 * width)
                 for i in signed)


def up_to_four(q, width, t, companions=()):
    """Check all one- and two-unit translation orbits, including repeated units."""
    roots = [t] + [pow(t, k, q) for k in companions]
    assert all(pow(z, width, q) == q - 1 for z in roots)
    powers = [1]
    for _ in range(1, 2 * width):
        powers.append(powers[-1] * t % q)
    logs = {v: i for i, v in enumerate(powers)}
    assert len(logs) == 2 * width
    singleton = (1,) * len(roots)
    table = {}
    first = None
    for i in range(width):
        value = (1 + powers[i]) % q
        key = (pow(value, 2 * width, q),) + tuple(
            (1 + powers[k * i % (2 * width)]) * pow(value, -k, q) % q
            for k in companions
        )
        if key == singleton:
            triple = (0, i, (logs[value] + width) % (2 * width))
            check_alias(triple, q, width, roots)
            return triple
        if key in table and first is None:
            j = table[key]
            ratio = value * pow(1 + powers[j], -1, q) % q
            shift = (logs[ratio] + width) % (2 * width)
            first = (0, i, shift, (shift + j) % (2 * width))
        table[key] = i
    if first is not None:
        check_alias(first, q, width, roots)
    return first


def alias(q, width, t):
    """Shortest missed pattern as powers of t in [0,2*width)."""
    result = up_to_four(q, width, t) or inherited(q, width, t)
    check_alias(result, q, width, [t])
    return result


def small_eight(q, z):
    """Find two quadruples with sums in one orbit at width 64 only."""
    assert pow(z, 64, q) == q - 1
    terms = [pow(z, j, q) for j in range(128)]
    logs = {value: i for i, value in enumerate(terms)}
    table = {}
    for tail in combinations_with_replacement(range(64), 3):
        indices = (0, *tail)
        value = sum(terms[i] for i in indices) % q
        key = pow(value, 128, q)
        if key in table:
            other, old = table[key]
            shift = logs[value * pow(old, -1, q) % q] + 64
            witness = indices + tuple((j + shift) % 128 for j in other)
            check_alias(witness, q, 64, [z])
            return witness
        table[key] = (indices, value)
    raise AssertionError("No eight-unit relation at width 64")


def pair(q, width, t):
    """Find a miss for t and t^129. Above four units this is an upper bound."""
    assert width == LARGEST and pow(t, width, q) == q - 1
    second = pow(t, 129, q)
    assert pow(t, width // 4, q) == pow(second, width // 4, q)
    assert up_to_four(q, width, t, (129,)) is None
    step = width // 64
    z = pow(t, step, q)
    assert z == pow(second, step, q)
    witness = tuple(step * k for k in small_eight(q, z))
    check_alias(witness, q, width, [t, second])
    return witness


def small_control():
    """Check the orbit argument by listing every signed pair at small widths."""
    counts = Counter()
    for q, width in ((17, 8), (97, 16), (193, 32)):
        t = next(z for z in range(2, q) if pow(z, width, q) == q - 1)
        for companions in ((), (3,), (5,), (9,), (3, 5)):
            units = [tuple(pow(t, j * k, q) for k in (1, *companions))
                     for j in range(2 * width)]
            sums = [tuple((x + y) % q for x, y in zip(units[i], units[j], strict=True))
                    for i, j in combinations_with_replacement(range(2 * width), 2)
                    if j - i != width]
            if set(units).intersection(sums):
                expected = 3
            elif len(set(sums)) < len(sums):
                expected = 4
            else:
                expected = 0
            assert len(up_to_four(q, width, t, companions) or ()) == expected
            counts[expected] += 1
    print("Small direct controls by distance, 0 means above four", dict(counts))


def fold(terms, q, width, t):
    """Signed sparse positions, including the negacyclic boundary."""
    out = [0] * (N // width)
    for pos, value in terms:
        turns, index = divmod(pos, N)
        power, offset = divmod(index, len(out))
        sign = -1 if turns % 2 else 1
        out[offset] = (out[offset] + sign * value * pow(t, power, q)) % q
    return out


def grouping(q, width, t, missed):
    _, base_width, base_t, _, _ = CASES[q]
    m = width // base_width
    length = N // width
    rng = Random(20261223135 + q + width)
    terms = [(rng.randrange(N), rng.randint(-20, 20)) for _ in range(128)]
    terms += [(-1, 1), (N, -3), (N - 1, 5), (N + 1, 7)]
    old = fold(terms, q, base_width, base_t)
    variants = [wide_root(q, width, base_width, base_t, r) for r in range(m)]
    assert len(set(variants)) == m
    for root in variants:
        assert pow(root, m, q) == base_t
        weights = [pow(root, j, q) for j in range(m)]
        direct = fold(terms, q, width, root)
        for c, actual in enumerate(direct):
            expected = sum(x * y for x, y in zip(old[c::length], weights, strict=True))
            assert expected % q == actual
    for offset in (0, length - 1):
        plant = [(offset + i * length, x) for i, x in coefficients(missed, width).items()]
        assert not any(fold(plant, q, width, t))
        assert fold(plant + [(offset, 1)], q, width, t)[offset] == 1
        assert fold(plant + [(N + offset, 1)], q, width, t)[offset] == q - 1
        assert any(fold(plant, q, base_width, base_t)) == (m > 1)
    check_alias(inherited(q, width, t), q, width, variants)
    if m > 1:
        small = alias(q, 2 * base_width, pow(t, m // 2, q))
        assert len(small) == 4
        lifted = [k * (m // 2) for k in small]
        zeros = [r for r, root in enumerate(variants)
                 if sum(pow(root, k, q) for k in lifted) % q == 0]
        assert zeros == list(range(0, m, 2))
    return variants


def sparse_control(q, variants):
    """Sharp examples for s consecutive tests of s nonzero old group values."""
    poly = [1]
    for index, root in enumerate(variants):
        assert len(poly) == index + 1 and all(poly)
        zeros = []
        for j, z in enumerate(variants):
            value = 0
            for coefficient in reversed(poly):
                value = (value * z + coefficient) % q
            if value == 0:
                zeros.append(j)
        assert zeros == list(range(index))
        poly = [(a - root * b) % q for a, b in zip([0] + poly, poly + [0], strict=True)]


def shared_sibling(q, t):
    """Each eight-term q partial can be reused after a modular rescale."""
    step = 1024
    ratio = pow(t, 128, q)
    second = pow(t, 129, q)
    assert pow(ratio, step // 2, q) == q - 1
    for first in range(step):
        factor = pow(ratio, first, q)
        for start in (0, 8):
            left = right = 0
            for i in range(start, start + 8):
                power = first + step * i
                x = (-1)**i * (first + i + 7)
                weight = pow(t, power, q)
                other = pow(second, power, q)
                assert other == factor * weight % q
                left += x * weight
                right += x * other
            assert (right - left * factor) % q == 0
    return second


def report():
    small_control()
    for q, (rho, base_width, base_t, _, _) in CASES.items():
        assert all(q % n for n in range(2, isqrt(q) + 1))
        width = base_width
        while width <= LARGEST:
            m = width // base_width
            t = wide_root(q, width, base_width, base_t)
            assert pow(t, width // 4, q) == q - rho
            missed = alias(q, width, t)
            variants = grouping(q, width, t, missed)
            if m > 1:
                assert up_to_four(q, width, t, (1 + 2 * base_width,)) is None
            print(q, width, t, len(missed), missed)
            if width == LARGEST:
                sparse_control(q, variants)
                second = shared_sibling(q, t)
                old = inherited(q, width, t)
                residue = sum(pow(second, k, q) for k in old) % q
                assert residue != 0
                print("Companion, old miss residue, common miss", second, residue, pair(q, width, t))
            width *= 2


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the arithmetic checks")
    report()
