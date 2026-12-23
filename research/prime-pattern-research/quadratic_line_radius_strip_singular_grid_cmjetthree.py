"""Check the odd branch multiplier and the sharp three-block spectral shift."""

from quadratic_line_radius_strip_singular_grid_cmslope import (
    add, eigenpair, mask_pair, scaled_table,
)


def odd_multiplier():
    """Read only odd columns, where a two-position shift represents one t."""
    size = 56
    rows = scaled_table(size, 65)
    odd = sum(1 << (2*k+1) for k in range(size))
    checks = controls = 0
    for r in (1, 2, 4, 8, 16):
        bound = 4 if r == 1 else 4*r+2
        for m in range(7):
            for degree in range(bound):
                base = rows[degree][m] & odd
                expected = base ^ (base << (2*r))
                if degree >= 2*r:
                    lower = rows[degree-2*r][m] & odd
                    expected ^= lower << (2*r)
                    if r > 1:
                        expected ^= lower
                actual = rows[degree][m+r] & odd
                if degree >= 4*r:
                    controls += actual != expected
                    lower = rows[degree-4*r][m] & odd
                    expected ^= lower ^ (lower << (2*r))
                assert actual == expected
                checks += 1
    assert controls > 0
    print("Odd branch checks, omitted last term failures", checks, controls)


def fresh_indices():
    first, last, digits = 57, 65, 25
    table = scaled_table(2*last+digits+1, digits)
    roots = [eigenpair(i, digits, table) for i in range(first, last+1)]
    checks = 0
    for gap in (4, 8):
        for left, right in zip(roots, roots[gap:]):
            translated = tuple(f ^ (f << gap) for f in left)
            discrepancy = mask_pair(add(translated, right), (1 << (3*gap+1))-1)
            assert discrepancy == (0, 1 << (3*gap))
            checks += 1
    print("Fresh sharp shifts", checks)


if __name__ == "__main__":
    odd_multiplier()
    fresh_indices()
