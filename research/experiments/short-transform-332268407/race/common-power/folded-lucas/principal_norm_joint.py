"""Check the binary-grid obstruction for joint quadratic selection."""

from itertools import product
from math import gcd

from principal_quadratics import FORMS, SMALL, adjustments, panel
from proth_eta import COUNT, EXPONENT


def cutoffs():
    max_k = 3 * COUNT - 1
    max_d = max(FORMS)
    max_form = max(sum(form) for forms in FORMS.values() for form in forms)
    height = 2**64 - 1
    bounds = {
        "Gaussian root": lambda r: 4 * max_k * r * height**2,
        "Any selected root": lambda r: 2 * max_k * (1 + max_d) * r * height**2,
        "Rational norm": lambda r: 2 * (max_form + 1 + max_k) * r * height**2,
        "Integral norm": lambda r: 2 * (max_form * r * height**2 + 1 + max_k),
    }
    for label, bound in bounds.items():
        step = next(s for s in range(1, 256) if bound(EXPONENT // s) < 2**s)
        r = EXPONENT // step
        assert bound(r) < 2**(EXPONENT // r)
        assert bound(r + 1) >= 2**(EXPONENT // (r + 1))
        print(label, step, r)


def evaluate(row, m):
    return sum(c << (m * i // len(row)) for i, c in enumerate(row))


def folded_square(row, k, m):
    """Coefficients for twice k times the square, with one wrap at m."""
    r = len(row)
    out = [0] * r
    for i, x in enumerate(row):
        for j, y in enumerate(row):
            carry = m * (i + j) // r - m * i // r - m * j // r
            scale = k if i + j < r else -1
            out[(i + j) % r] += (2 - carry) * scale * x * y
    return out


def controls(m, k, prime):
    n = (k << m) + 1
    assert (pow(3, n // 2, n) == n - 1) == prime
    shifts = {p: pow(2, m, p) for p in SMALL}
    selected = tuple(panel(k, shifts, adjustments(k).get(k)))
    assert len(selected) == 8
    roots = norms = 0
    for r in range(1, 5):
        rows = list(product((-1, 0, 1), repeat=r))
        numbers = [evaluate(row, m) for row in rows]
        assert len(numbers) == len(set(numbers))
        for row, value in zip(rows, numbers):
            folded = folded_square(row, k, m)
            assert max(map(abs, folded)) <= 2 * k * r
            assert (evaluate(folded, m) - 2 * k * value**2) % n == 0
        units = [q for q in numbers if gcd(q, n) == 1]
        targets = {n * z**2 for z in numbers if z}
        for d in selected:
            assert 2 * k * r * (1 + d) < 2**(m // r)
            for p, q in product(numbers, units):
                assert (p * p + d * q * q) % n
                roots += 1
            for a, b, c in FORMS[d]:
                assert 2 * r * (a + b + c + k + 1) < 2**(m // r)
                for x, y in product(numbers, repeat=2):
                    assert a * x * x + b * x * y + c * y * y not in targets
                    norms += len(numbers) - 1
    # The forced squareclass gives a two-slot witness even on composites.
    q = evaluate((0, 1), m)
    assert 1 + 2 * k * q * q == n and gcd(q, n) == 1
    print(m, k, prime, selected, roots, norms)
    return roots, norms


if __name__ == "__main__":
    cutoffs()
    cases = [(75, 5, True), (79, 44, True), (75, 35, False), (79, 26, False)]
    checks = [controls(*case) for case in cases]
    print("Total root pairs and norm triples", *map(sum, zip(*checks)))
    # A dense witness outside the bound at 40961.
    assert evaluate((31, 0), 13)**2 + evaluate((8, 3), 13)**2 == (5 << 13) + 1
