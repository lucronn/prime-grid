"""Finite controls for the corrected spectral quotient and its first derivative."""

from quadratic_line_radius_strip_singular_grid_cmslope import (
    add, eigenpair, mask_pair, scaled_table, translate,
)


def branch():
    size = 42
    rows = scaled_table(size, 47)
    odd = sum(1 << (2*i+1) for i in range(size))
    checks = failures = 0
    for r in (2, 4, 8):
        for degree in range(7):
            derivative = 0
            if degree % 2:
                translated = translate(1 << (degree-1))
                derivative = sum(1 << (2*j+1) for j in range(degree) if translated >> j & 1)
            for k in range(6*r):
                expected = 0
                for delay in (0, 2*r, 4*r):
                    if k >= delay:
                        bits = rows[k-delay][degree] & odd
                        expected ^= bits ^ (bits << (2*r))
                actual = rows[k][degree+r] & odd
                failures += actual != expected
                if k == 6*r-2:
                    expected ^= derivative
                assert actual == expected
                checks += 1
    assert failures == 9
    print("Branch digits, missing derivative failures", checks, failures)


def quotient(first, last, gap):
    digits = 4*gap-1
    table = scaled_table(2*last+digits+1, digits)
    roots = [eigenpair(i, digits, table) for i in range(first, last+1)]
    failures = 0
    for i, (left, right) in enumerate(zip(roots, roots[gap:]), start=first):
        common = tuple(a ^ (a << gap) ^ (a << (3*gap)) for a in left)
        error = mask_pair(add(common, right), (1 << digits)-1)
        high = 1 << (digits-1)
        # The root has constant omega. Multiplying the proposed quotient
        # error by it gives 1+omega for even i and 1 for odd i.
        assert error == (high, 0 if i % 2 else high)
        failures += error != (high, high)
    assert failures > 0
    print("Gap, full comparisons, fixed coefficient failures", gap, len(roots)-gap, failures)


if __name__ == "__main__":
    branch()
    quotient(0, 11, 4)
    quotient(66, 75, 8)
