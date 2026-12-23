"""Five-state support certificate and independent square-count controls."""

from itertools import combinations
from math import isqrt
from time import process_time

from proth_diffusion_bridge import L
from proth_diffusion_scalar import multiply
from proth_diffusion_slope import direct


def section(terms, digit, residue):
    """Multiply by T^digit and take a base-four section in U, using D=D^4+U."""
    result = set()
    for u, d in terms:
        u += digit
        quotient, remainder = divmod(d + 8 * digit, 4)
        for j in range(remainder + 1):
            if j & ~remainder or (u + j) % 4 != residue:
                continue
            term = ((u + j) // 4, quotient + remainder - j)
            result.symmetric_difference_update((term,))
    return frozenset(result)


def small_coefficient(terms, digit, index):
    """Read through index five by D=1+U+U^4 modulo U^6."""
    result = 0
    for u, d in terms:
        value = 1
        for _ in range(d + 8 * digit):
            value = (value ^ (value << 1) ^ (value << 4)) & 63
        result ^= value << (u + digit)
    return (result >> index) & 1


def machine():
    states = [(frozenset({(0, 1)}), frozenset())]
    transitions = []
    outputs = []
    for left, right in states:
        row = []
        for c in range(4):
            child = (section(left ^ right, c, 0), section(left, c, 3))
            if child not in states:
                states.append(child)
            row.append(states.index(child))
        transitions.append(row)
        outputs.append(
            [
                small_coefficient(left ^ right, c, 2) ^ small_coefficient(left, c, 5)
                for c in range(6)
            ]
        )
    assert len(states) == 5
    for i, (state, row, output) in enumerate(
        zip(states, transitions, outputs, strict=True)
    ):
        assert output[:2] == [0, 0]
        print(
            "State, monomials, children, output",
            i,
            [sorted(v) for v in state],
            row,
            output,
        )
    assert transitions[0][0] == 0 and outputs[0][2] == 1
    return transitions, outputs


def indices(k):
    """List the short test only on small examples."""
    if k <= 0:
        return [0]
    return indices(k - 1) + [4 ** (k - 1) + v for v in indices(k - 2)]


def explicit(transitions, outputs):
    """Use literal polynomial powers of D in U, with no state recursion."""
    comparisons = 0
    for k in range(5):
        scale = 4**k
        mask = sum(1 << (2 * scale + 3 * n) for n in indices(k + 1))
        size = mask.bit_length()
        assert 5 * (size - 1) < 26 * scale
        series = 1
        i = 1
        while i < size:
            series |= 1 << i
            i *= 4
        theta = sum(1 << (8 * r + 1) for r in range(size // 8 + 1) if series >> r & 1)
        for s in range(size):
            state = 0
            top = s
            for _ in range(k):
                top, digit = divmod(top, 4)
                state = transitions[state][digit]
            actual = (mask & series).bit_count() % 2
            assert actual == outputs[state][top]
            assert not actual or s >= 2 * scale
            comparisons += 1
            series = multiply(series, theta, size)
    print("Direct monomial comparisons", comparisons)


def square_check():
    """Compute all filtered q positions and search for any shorter representation."""
    k = 4
    limit = 1 + 16 * 4**k
    degrees = range(17, limit + 1, 24)
    target = sum((len(direct(n)) % 2) << i for i, n in enumerate(degrees))
    delta = sum(1 << (y * y) for y in range(1, isqrt(limit) + 1, 2))
    eighth = sum(1 << (8 * y * y) for y in range(1, isqrt(limit // 8) + 1, 2))
    columns = []
    value = delta
    for _ in range((limit - 1) // 8 + 1):
        columns.append(sum((value >> n & 1) << i for i, n in enumerate(degrees)))
        value = multiply(value, eighth, limit + 1)
    chosen = 0
    for j in range(k + 1):
        chosen ^= columns[2 * 4**j]
    assert chosen == target
    # Meeting two sums of at most two terms covers every set of at most four.
    short = {0, *columns}
    short.update(a ^ b for a, b in combinations(columns, 2))
    assert all(target ^ row not in short for row in short)
    print(
        "Filtered degrees, columns, short sums, minimum terms",
        len(degrees),
        len(columns),
        len(short),
        k + 1,
    )


if __name__ == "__main__":
    start = process_time()
    explicit(*machine())
    square_check()
    for n in (L + 6, L + 7):
        k = (n - 5) // 2
        assert 2 * k + 4 < n <= 2 * k + 6
        assert k + 1 == 83_048_202
        print("Boundary exponent and sharp support", n, k + 1)
    print("CPU seconds", round(process_time() - start, 4))
