"""Verify the next translated spectral digit and the raw Mahler leading terms."""

from quadratic_line_radius_strip_singular_grid_cmcycle import determinant, graph
from quadratic_line_radius_strip_singular_grid_cmslope import (
    add, digit, eigenpair, mask_pair, normalized_residual, scaled_table, translate,
)


def seeds():
    """Enumerate the two three-digit lifts independently of the eigenvector solver."""
    coefficients = [translate(word) for word in determinant(graph(3))]
    for i in (0, 1):
        safe = min(max(16, (j*j+1)//2)+2*i*(i+1)-(2*i+1)*j for j in range(9))
        assert safe >= 3
        lifts = []
        for first in range(0, 8, 2):
            for second in range(1, 8, 2):
                root = (first, second)
                if normalized_residual(coefficients, i, root, 3) == (0, 0):
                    lifts.append(tuple(digit(root, j) for j in range(3)))
        assert lifts == [(2, 1, 1-i)]
        print("Cone index, safe digits, unique lift", i, safe, lifts)


def fresh_range():
    first, last, digits = 40, 56, 18
    table = scaled_table(2*last+digits+1, digits)
    roots = [eigenpair(i, digits, table) for i in range(first, last+1)]
    shifts = control_failures = 0
    for gap in (2, 4, 8):
        mask = (1 << (2*gap+1))-1
        expected = (0, 1 << (2*gap)) if gap == 2 else (0, 0)
        for root, shifted in zip(roots, roots[gap:]):
            translated = tuple(column ^ (column << gap) for column in root)
            discrepancy = mask_pair(add(shifted, translated), mask)
            assert discrepancy == expected
            control_failures += discrepancy != (0, 0)
            shifts += 1
    assert control_failures == len(roots)-2
    print("Translated checks, missing correction failures", shifts, control_failures)

    checks = 0
    differences = roots
    for r in range(len(roots)):
        degree = r+r%2
        assert degree < digits
        for i, value in enumerate(differences, start=first):
            expected = 2 if r%2 == 0 else 1+2*(i%2)
            assert mask_pair(value, (1 << degree)-1) == (0, 0)
            assert digit(value, degree) == expected
            checks += 1
        differences = [add(x, y) for x, y in zip(differences, differences[1:])]
    print("Difference checks through order", len(roots)-1, checks)


if __name__ == "__main__":
    seeds()
    fresh_range()
