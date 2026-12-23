"""Small square dilations, weighted projections and a direct trace check."""

from collections import Counter
from functools import cache
from math import gcd, isqrt

from quadratic_line_radius_strip_riesel import mark
from quadratic_line_radius_strip_singular_hecke import divisor_mark
from quadratic_line_radius_strip_singular_one_word import Circle48
from theta_decode import Field


norm_parity = cache(mark)


def square_terms(last, step, delta, k, t, stats):
    """The only tested dilation prime in class seven modulo 24 is seven."""
    common = gcd(k, step)
    gap = k//common
    top = k*last+t*(step//delta)
    data = []
    for r in range(top//step+1):
        label = top-r*step
        assert label > 0 and label % 24 == 7
        d = gcd(k, (t-delta*r)*step)
        assert d == common*gcd(gap, t-delta*r)
        primary = norm_parity(label//d) if isqrt(d)**2 == d else 0
        if primary and d < k:
            stats["off-center marks"] += 1
        correction = int(d % 7 == 0 and label == 7*isqrt(label//7)**2)
        actual = divisor_mark(label)
        assert actual == primary ^ correction
        if k in (25, 49):
            assert not correction
            assert actual == (norm_parity(label//k) if (t-delta*r) % gap == 0 else 0)
        stats["corrections"] += correction
        stats["terms"] += 1
        data.append(actual)
    stats["probes"] += 1
    return data


def evaluate(field, bits, weight):
    result = 0
    for bit in reversed(bits):
        result = field.mul(result, weight) ^ bit
    return result


def trace_check(bits):
    """Compute the five conjugates via actual squaring modulo T^5=alpha."""
    field = Field(4)
    alpha = field.generator(5)
    value = [evaluate(field, bits[i::5], alpha) for i in range(5)]
    projected = [0]*5
    for _ in range(5):
        for i in range(5):
            projected[i] ^= value[i]
        for _ in range(4):
            squared = [0]*5
            for i, coefficient in enumerate(value):
                square = field.mul(coefficient, coefficient)
                squared[2*i % 5] = field.mul(square, alpha) if 2*i >= 5 else square
            value = squared
    assert projected == [evaluate(field, bits[::5], alpha), 0, 0, 0, 0]


def phases(data, last, step, field, alpha, stats):
    dense = data[::5]
    assert not any(bit for r, bit in enumerate(data) if r % 5)
    assert dense == [norm_parity(label) for label in range(last, 0, -(step//5))]
    target = [norm_parity(label) for label in range(last, 0, -step)]
    expected = evaluate(field, target, alpha)
    root = field.power(alpha, pow(5, -1, 2**24+1))
    unity = field.generator(5)
    total = 0
    for _ in range(5):
        assert field.power(root, 5) == alpha
        total ^= evaluate(field, dense, root)
        root = field.mul(root, unity)
    assert total == expected
    observed = evaluate(field, data, alpha)
    alternate = evaluate(field, target, field.power(alpha, 25))
    stats["one-phase errors"] += observed != alternate
    trace_check(dense)
    stats["phase and trace rows"] += 1


def controls(heights, field, alpha):
    stats = Counter()
    for height in heights:
        delta = 4**height
        D = 8*delta
        m = 105*D
        first = D*(2*pow(D, -1, 105) % 105)-1
        assert 0 < first < m and first % 105 == 1
        for step in (m, 5*m, 7*m):
            last = first+2*step
            for k in (25, 49):
                for t in (-delta, 0, 1):
                    data = square_terms(last, step, delta, k, t, stats)
                    if k == 25 and t == 0 and step % 25:
                        phases(data, last, step, field, alpha, stats)
        if height in (1, 3):
            for k in (121, 625, 1225):
                square_terms(first+2*m, m, delta, k, 0, stats)
    assert min(stats[key] for key in ("off-center marks", "corrections", "one-phase errors"))
    print("heights", heights, dict(stats))


def production():
    order = 2**24+1
    assert order == 97*257*673
    for A in (97, 97**2):
        modulus = A*order
        assert pow(2, 48*A, modulus) == 1
        assert pow(2, 48*(A//97), modulus) != 1
    assert (32//2-1)**2*8 > 25*32
    assert 7_460_379 > 97**2+1
    assert 6+(332_192_831).bit_length() < 110_730_945
    for A in (5, 25, 97, 97**2):
        print("peeling density, terms", A, A*7_460_379-A//2)


if __name__ == "__main__":
    production()
    field = Circle48()
    alpha = field.generator(2**24+1)
    controls((1, 2), field, alpha)
    controls((3, 4), field, alpha)
