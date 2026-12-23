"""Compare literal upper digit rows with the shifted arithmetic labels."""

from functools import cache
from itertools import count
from math import isqrt
from time import process_time

from flint import ctx, nmod_poly

CUTS = (1, 2, 4, 8, 16, 32)
TWELVE = tuple(
    (a, h) for h in (29, 21, 13) for a in ((3, 5, 11, 13) if h == 13 else (1, 7, 9, 15))
)
FOUR = tuple((a, h) for a in (1, 15) for h in (28, 29))
MASKS = (TWELVE, FOUR)


def positions(bits):
    while bits:
        least = bits & -bits
        yield least.bit_length() - 1
        bits ^= least


def digit_rows(scale):
    """Build u^(-x) D_x(Delta(u)) by appending the lowest digit."""
    size = 29 * scale // 64 + 1
    keep = (1 << size) - 1
    # Powers of Delta(u)/u. Constant coefficient one.
    shifts = [i * i - 1 for i in range(1, isqrt(size) + 1, 2)]
    units = [1]
    for _ in range(1, scale):
        value = 0
        for shift in shifts:
            value ^= units[-1] << shift
        units.append(value & keep)

    rows = [(0,)]
    for x in range(1, scale):
        value = 0
        for z in range(min(x // 2, (size - 1) // 2) + 1):
            digit = x - 2 * z
            if digit & ~(2 * x + 1):
                continue
            for j in rows[z]:
                shift = 2 * z + 4 * j
                if shift >= size:
                    break
                value ^= units[digit] << shift
        rows.append(tuple(positions(value & keep)))
    return rows


def raw_series(a, size):
    """Use v=q^4 and shift the fourth section of the raw row up by four."""
    raw = [0] * size
    theta = [0] * size
    unit = [0] * size
    bound = isqrt(size) + 3
    for k in range(-bound, bound + 1):
        degree = 16 * k * k + a * k
        if degree < size:
            theta[degree] ^= 1
        for j in range(1, isqrt(4 * size) + 1):
            degree = j * j + 4 * k * k + a * k
            if degree % 4 == 0 and degree // 4 + 4 < size:
                raw[degree // 4 + 4] ^= 1

    # X(v^16,v^a)/v^a by the original signed Lambert sum.
    span = (size + a) // 32 + 1
    for k in range(-span, span + 1):
        b = abs(32 * k + a)
        for degree in range(b - a, size, 2 * b):
            unit[degree] ^= 1
    theta_inv = nmod_poly(theta, 2).inverse_series_trunc(size)
    unit_inv = nmod_poly(unit, 2).inverse_series_trunc(size)
    return raw, nmod_poly(raw, 2).mul_low(theta_inv, size), unit_inv


def direct(scale):
    """Start from each complete row and remove the literal weights below the cut."""
    rows = digit_rows(scale)
    checkpoints = {scale // cut: cut for cut in CUTS}
    outputs = {}
    terms = set(TWELVE + FOUR)
    for a in range(1, 16, 2):
        degrees = {h: h * scale // 4 + 4 for b, h in terms if b == a}
        size = max(degrees.values()) + 1
        raw, level, unit_inv = raw_series(a, size)
        answer = {h: raw[degree] for h, degree in degrees.items()}
        for x, row in enumerate(rows):
            shift = (16 - a) * x
            if shift < size:
                for h, degree in degrees.items():
                    for j in row:
                        index = degree - shift - 16 * j
                        if index < 0:
                            break
                        answer[h] ^= int(level[index])
                remaining = size - shift - (16 - a)
                if remaining > 0:
                    level = level.mul_low(unit_inv, remaining)
            if x + 1 in checkpoints:
                for h, bit in answer.items():
                    outputs[a, h, checkpoints[x + 1]] = bit
    return outputs


def offsets(a):
    yield a
    for k in count(1):
        yield 32 * k - a
        yield 32 * k + a


def inverse_height_series(a, size):
    """Invert H_a(t) by binary long division, independently of FLINT."""
    series = 0
    for b in offsets(a):
        lead = (b - a) // 2
        if lead >= size:
            break
        for degree in range(lead, size, b):
            series ^= 1 << degree
    assert series & 1
    remainder = 1
    inverse = 0
    for j in range(size):
        if (remainder >> j) & 1:
            inverse |= 1 << j
            remainder ^= series << j
    assert not remainder & ((1 << size) - 1)
    return inverse


def high_labels(a, h, cut, radius=None):
    """At finite radius include all signed heights with positive square argument."""

    def last(b):
        height = h * cut - 4 * (b - a)
        if radius is None:
            return height // 8
        return (b * b + 16 * radius * height - 1) // (128 * radius)

    inverse = inverse_height_series(a, last(a) + 1)
    labels = {(a, h * cut)}
    for b in offsets(a):
        if radius is not None and b >= 32 * radius - a:
            break
        top = last(b)
        if top < 0:
            break
        coeffs = 0
        for shift in range(0, top + 1, b):
            coeffs ^= inverse << shift
        for j in positions(coeffs & ((1 << (top + 1)) - 1)):
            labels.symmetric_difference_update([(b, h * cut - 4 * (b - a) - 8 * j)])
    return labels


@cache
def parity(number):
    """Positive odd first coordinate and positive even second coordinate."""
    result = 0
    assert number > 0 and number % 2
    for x in range(1, isqrt(number - 1) + 1, 2):
        rest = number - x * x
        result ^= int(isqrt(rest) ** 2 == rest)
    return result


def target_counts(mask):
    counts = []
    for cut in CUTS:
        combined = set()
        for a, h in mask:
            combined ^= high_labels(a, h, cut)
        zero = [b for b, height in combined if height == 0]
        constant = sum(parity(b * b) for b in zero) % 2
        counts.append((len(combined), len(zero), constant))
    return counts


def compare(scale, mask, literal):
    results = []
    for cut in CUTS:
        radius = scale // cut
        total = 0
        negative_terms = 0
        negative_changes = 0
        zero_changes = 0
        for a, h in mask:
            positive = zero = negative = 0
            for b, height in high_labels(a, h, cut, radius):
                bit = parity(b * b + 16 * radius * height)
                if height < 0:
                    negative_terms += 1
                    negative ^= bit
                elif height == 0:
                    zero ^= bit
                else:
                    positive ^= bit
            expected = positive ^ zero ^ negative
            assert expected == literal[a, h, cut], (a, h, cut, scale)
            total ^= expected
            negative_changes += negative
            zero_changes += zero
        results.append((total, negative_terms, negative_changes, zero_changes))
    return results


def main():
    ctx.threads = 1
    start = process_time()
    assert (29, 0) in high_labels(3, 13, 8) and parity(29 * 29)
    assert (53, -8) in high_labels(11, 13, 32, 16) and parity(53 * 53 - 16 * 16 * 8)
    for mask in MASKS:
        print("Target", len(mask), target_counts(mask))
    for scale in (512, 1024):
        literal = direct(scale)
        for mask in MASKS:
            print("Scaled", scale, len(mask), compare(scale, mask, literal))
    print("CPU seconds", round(process_time() - start, 4))


if __name__ == "__main__":
    main()
