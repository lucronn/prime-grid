"""Dyadic secant digits and interior contributions at the next scalar order."""

from quadratic_line_radius_strip_singular_grid_cmslope import (
    add, digit, eigenpair, mult, power, scaled_table, translate,
)


def terms(*degrees):
    return sum(1 << j for j in degrees)


def branch_checks():
    rows = scaled_table(48, 49)
    odd = sum(1 << (2*i+1) for i in range(48))

    def h0(k, m):
        value = rows[k][m]
        return ((value << 1) ^ value) & odd

    def h1(k, m):
        return rows[k][m] & odd

    checks = failures = 0
    for r in (4, 8):
        for m in range(7):
            for k in range(6*r+2):
                predicted = h0(k, m) << (2*r)
                actual = h0(k, m+r)
                failures += predicted != actual
                if k >= 6*r:
                    predicted ^= h0(k-6*r, m) << (8*r)
                assert predicted == actual

                predicted = 0
                for delay in range(0, k+1, 2*r):
                    current = h1(k-delay, m)
                    predicted ^= current ^ (current << (2*r))
                j = k-(6*r-2)
                if m % 2 and j >= 0:
                    predicted ^= h1(j, m-1)
                    if j >= 2:
                        predicted ^= h1(j-2, m)
                assert predicted == h1(k, m+r)
                checks += 2
    assert failures > 0
    print("Branch digits, missing affine failures", checks, failures)


def scale_checks():
    for m in (16, 32, 64, 128, 256, 512):
        def interpolate(poly):
            return poly ^ ((poly ^ translate(poly)) << m)

        a = interpolate(terms(m-3, m-1))
        b = interpolate(terms(m-10, m-6, m-2, m-1))
        b ^= translate(terms(m-6, m-3, m-2, m-1)) << m
        b ^= terms(m+4, m+8, 2*m+4, 2*m+8)
        assert a >> (m+3) & 1 and b >> (m+2) & 1

        def binomial_part(poly, j):
            return sum(1 << k for k in range(poly.bit_length()) if poly >> k & 1 and k & j == j)

        parts = [binomial_part(a, 1) << 3]
        for poly, j in ((a, 1), (a, 3), (b, 1), (b, 2)):
            parts.append(translate(binomial_part(poly, j)))
        orders = [((f >> 1) & ((1 << m)-1)).bit_count() % 2 for f in parts]
        assert orders == [1, 0, 1, 1, 0]
        print("Scale and five contributions", m, orders)


def secants():
    bits = 64
    mask = (1 << bits)-1
    table = scaled_table(2*18+bits+1, bits)
    comparisons = 0
    for i in (0, 1, 2):
        root = eigenpair(i, bits, table)
        inverse = power(root, 3*bits-1, bits)
        digits = []
        ratios = {}
        for gap in (4, 8, 16):
            shifted = eigenpair(i+gap, bits, table)
            ratio = mult(shifted, inverse, mask)
            ratios[gap] = mult(ratio, power((11, 0), bits-gap, bits), mask)
            error = add(ratios[gap], (1, 0))
            degree = 4*gap-2
            assert (error[0] | error[1]) & ((1 << degree)-1) == 0
            assert digit(error, degree) == 2+i%2
            digits.append(digit(error, degree+1))
        print("Start and next secant digits", i, digits)
        assert all((x ^ y) == 1 for x, y in zip(digits, digits[1:]))
        for gap in (4, 8):
            for stride in (1, 2, 4):
                j = gap//stride
                for base in ((3, 0), (1, 2)):
                    t = add(power(base, 4*gap, bits), (1, 0))
                    for tilt in ((1, 0), (3, 0), (1, 1 << (4*stride))):
                        short = mult(ratios[gap], power(tilt, j, bits), mask)
                        long = mult(ratios[2*gap], power(tilt, 2*j, bits), mask)
                        numerator = add(add(long, (1, 0)), mult(t, add(short, (1, 0)), mask))
                        support = numerator[0] | numerator[1]
                        assert support
                        order = (support & -support).bit_length()-1
                        assert order <= 8*gap-1
                        comparisons += 1
    print("Sparse triple bounds", comparisons)


if __name__ == "__main__":
    scale_checks()
    branch_checks()
    secants()
