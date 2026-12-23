"""Test stationary half-precision recovery using direct Witt matrix products."""
from time import process_time

from flint import ctx

from grid_cube_pole import POLE, artin, bits, factors, mul, power
from grid_igusa_witt import LIMIT


def matrices():
    """Build normalized entries directly so division by W loses no top bits."""
    series = artin(2*LIMIT)
    coeff = [(series >> i) & 1 for i in range(2*LIMIT)]
    mask = (1 << LIMIT) - 1
    for group in factors(LIMIT, series):
        for i in reversed(range(2*LIMIT)):
            for delay, shift in group:
                if shift > i:
                    break
                coeff[i] ^= (coeff[i-shift] << delay) & mask

    def row(i, offset):
        return [(coeff[offset-j] << i) & mask if j <= offset else 0 for j in range(LIMIT)]

    return [[row(i, 2*i+parity) for i in range(LIMIT)] for parity in (0, 1)]


def dot(left, right, precision):
    result = 0
    for a, b in zip(left, right, strict=True):
        if a and b:
            result ^= mul(a, b, precision)
    return result


def apply(matrix, vector, precision):
    return [dot(row, vector, precision) for row in matrix]


def scale(vector, factor, precision):
    return [mul(x, factor, precision) for x in vector]


def inverse(unit, precision):
    assert unit & 1
    return power(unit, (1 << precision.bit_length()) - 1, precision)


def iterate(outer, inner, precision):
    """Normalized iteration of A B or of its transpose, with no full-size root."""
    vector = [1] + [0] * (LIMIT - 1)
    for _ in range(precision + 2):
        middle = apply(inner, vector, precision)
        product = apply(outer, middle, precision)
        updated = scale(product, inverse(product[0], precision), precision)
        if vector == updated:
            return vector, middle, product[0]
        vector = updated
    raise AssertionError("Normalized iteration failed to stabilize")


def recover(a, b, v, y, left, j, unit, k):
    width = 2*k
    n = width - 1
    tau = sum(1 << (1 << i) for i in range(n.bit_length()))
    bv = apply(b, v, width)
    ay = apply(a, y, width)
    denominator = dot(left, v, width)
    numerator = dot(j, bv, width) ^ dot(left, ay, width) ^ dot(j, y, width)
    root = mul(numerator, inverse(denominator, width), width)

    base = mul(tau, power(inverse(unit, width), n, width), width)
    h = mul(tau, power(inverse(unit, k), n+1, k), k)
    h = mul(h, inverse(denominator, k), k)
    weighted_left = scale(left, h, k)
    weighted_j = scale(j, h, k)
    correction = dot(weighted_j, bv, width) ^ dot(weighted_left, ay, width)
    correction ^= mul(unit, dot(weighted_left, v, width), width)
    return root, (base ^ correction) >> n, correction >> n


def check():
    a, b = matrices()
    size = LIMIT // 2
    v, y, unit = iterate(a, b, size)
    left, j, second = iterate(list(zip(*b)), list(zip(*a)), size)
    assert unit == second
    reference = int.from_bytes(POLE.read_bytes(), "little")
    answers = []
    changed = 0
    for k in range(1, size+1):
        mask = (1 << k) - 1
        vectors = [[entry & mask for entry in vector] for vector in (v, y, left, j)]
        root, answer, correction = recover(a, b, *vectors, unit & mask, k)
        assert root == reference & ((1 << (2*k)) - 1)
        tau = sum(1 << (1 << i) for i in range((2*k-1).bit_length()))
        expected = mul(tau, power(reference, 2*LIMIT+1-2*k, 2*k), 2*k) >> (2*k-1)
        assert answer == expected
        answers.append(str(answer))
        changed += correction
    print("Matched widths, root coefficients, corrected bits", size, size*(size+1), changed)
    print("Zero-offset parity by K", "".join(answers))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    check()
    print("CPU seconds", round(process_time()-start, 3))
