"""Exact upper bounds and small local-image checks for affine cyclotomic sieves."""

from collections import Counter
from fractions import Fraction
from math import ceil, isqrt


HEIGHT_BITS = 340_000_000
MAX_DEGREE = 430_000_000
EXCEPTION_DEGREE = 25_000_000


def log_caps(bits):
    """Natural-log bounds by rational dimension and determinant support."""
    assert bits >= 32
    cutoff = 1 << bits
    height = HEIGHT_BITS
    degree = MAX_DEGREE
    small = EXCEPTION_DEGREE

    def plane_tail(d):
        return Fraction(cutoff + d, cutoff * (cutoff - d))

    return {
        "scalar": Fraction(height, bits * (cutoff - 1)),
        "line": Fraction(height + 2 * degree, bits * (cutoff - degree)),
        "line_drop": Fraction(3 * height + 5 * small, bits * (cutoff - small)),
        "plane": plane_tail(degree),
        "plane_drop": plane_tail(small)
        + Fraction(2 * height + 5 * small, bits * (cutoff - small)),
    }


def trial_count(multiplier):
    """Enclose the tiny Bernoulli hazard and log(2) by finite rational sums."""
    p = multiplier / 2_231_746
    hazard = sum(p**i / i for i in range(1, 4))
    upper_hazard = hazard + p**4 / (4 * (1 - p))
    # log(2) = 2 atanh(1/3), bounded past the last term by a geometric series.
    log_two = sum(Fraction(2, i * 3**i) for i in range(1, 32, 2))
    upper_log_two = log_two + Fraction(2, 33 * 3**33) * Fraction(9, 8)
    lower = log_two / upper_hazard
    upper = upper_log_two / hazard
    count = ceil(upper)
    assert count - 1 < lower <= upper <= count
    return count


def report_bounds():
    assert 3**43 > 2**68 and 68 * MAX_DEGREE == 86 * HEIGHT_BITS
    assert 14 * EXCEPTION_DEGREE > HEIGHT_BITS
    base_count = trial_count(Fraction(1))
    print("Reference jobs", base_count)
    for bits in (32, 38, 40, 46, 61, 81, 83):
        caps = log_caps(bits)
        largest = max(caps, key=caps.get)
        bound = 1 / (1 - caps[largest])
        assert 1 < bound < Fraction(101, 100)
        # Round the excess upward to six significant figures.
        excess = bound - 1
        places = 5
        while excess * 10**places < 100_000:
            places += 1
        digits = ceil(excess * 10**places)
        print(bits, largest, f"excess <= {digits}e-{places}", "jobs >=", trial_count(bound))


def polynomial(x, y, degree, third):
    value = x**degree + y**degree
    if third:
        value -= (x * y) ** (degree // 2)
    return value


def root_by_order(point, q, index):
    x, y = point
    if y % q == 0:
        return False
    ratio = x * pow(y, -1, q) % q
    return pow(ratio, index, q) == 1 and all(
        pow(ratio, index // p, q) != 1 for p in (2, 3) if index % p == 0
    )


def predicted_hit(origin, steps, q, index, degree):
    """Classify an affine image using only projective directions and order."""
    root_count = degree if (q - 1) % index == 0 else 0
    nonzero = [(a, c) for a, c in steps if a % q or c % q]
    if not nonzero:
        if all(u % q == 0 for u in origin):
            return "empty", None
        return "point", Fraction(root_by_order(origin, q, index))
    a, c = nonzero[0]
    if any((a * v - c * u) % q for u, v in nonzero[1:]):
        return "plane", Fraction(root_count, q + 1)
    x, y = origin
    if (x * c - y * a) % q == 0:
        return "radial", Fraction(root_by_order((a, c), q, index))
    omitted = root_by_order((a, c), q, index)
    return "line", Fraction(root_count - omitted, q)


def actual_hit(origin, steps, q, degree, third):
    """Enumerate the parameter domain, retaining equal multiplicities."""
    x, y = origin
    a, c = steps[0]
    u, v = steps[1] if len(steps) > 1 else (0, 0)
    hits = total = 0
    for t in range(q):
        for s in range(q if len(steps) > 1 else 1):
            xx = (x + a * t + u * s) % q
            yy = (y + c * t + v * s) % q
            if xx or yy:
                total += 1
                hits += polynomial(xx, yy, degree, third) % q == 0
    return Fraction(hits, total) if total else None


def compare_images(q, index, degree, third, counts):
    cases = (
        ((0, 1), [(1, 0)]),
        ((0, 1), [(1, 2)]),
        ((1, 0), [(0, q)]),
        ((1, 2), [(q, 2 * q)]),
        ((q, q), [(2 * q, q)]),
        ((1, 2), [(2, 4)]),
        ((0, 0), [(1, 0), (0, 1)]),
        ((0, 1), [(1, 2), (2, q + 4)]),
        ((0, 0), [(1, 2), (2, q + 4)]),
        ((1, 2), [(q, 0), (0, q)]),
        ((0, 0), [(q, 0), (0, q)]),
    )
    for origin, steps in cases:
        kind, expected = predicted_hit(origin, steps, q, index, degree)
        observed = actual_hit(origin, steps, q, degree, third)
        assert observed == expected, (q, index, origin, steps, expected, observed)
        counts[kind] += 1
    for intercept in (0, 1, q):
        for step in (1, 7, q):
            expected = 1 if step % q else q * (intercept % q == 0)
            assert sum((intercept + t * step) % q == 0 for t in range(q)) == expected
            counts["scalar"] += 1


def check_degrees(exponents):
    counts = Counter()
    for exponent in exponents:
        degree = 2**exponent
        for third in (False, True):
            index = (3 if third else 2) * degree
            for x in range(-8, 9):
                for y in range(-8, 9):
                    k = max(abs(x), abs(y))
                    value = polynomial(x, y, degree, third)
                    high = (3 * k**2) ** (degree // 2)
                    assert value <= high <= 2**degree * value
                    counts["norm"] += 1
            for q in range(2, 98):
                if index % q == 0 or any(q % d == 0 for d in range(2, isqrt(q) + 1)):
                    continue
                roots = {x for x in range(q) if polynomial(x, 1, degree, third) % q == 0}
                assert roots == {x for x in range(q) if root_by_order((x, 1), q, index)}
                assert len(roots) == (degree if (q - 1) % index == 0 else 0)
                counts["fields"] += 1
                compare_images(q, index, degree, third, counts)
    print("Exponents", list(exponents), dict(counts))


def controls():
    for origin, steps, ratio in (
        ((0, 1), [(1, 2)], Fraction(4, 3)),
        ((1, 0), [(0, 5)], Fraction(5, 3)),
        ((0, 0), [(1, 0), (0, 1)], Fraction(10, 9)),
    ):
        assert (1 - actual_hit(origin, steps, 5, 2, False)) / Fraction(3, 5) == ratio
    assert [(t * t + 1) % 5 == 0 for t in range(4)] == [False, False, True, True]
    print("Three local lift controls and short interval passed")


if __name__ == "__main__":
    report_bounds()
    controls()
    check_degrees(range(1, 3))
    check_degrees(range(3, 6))
