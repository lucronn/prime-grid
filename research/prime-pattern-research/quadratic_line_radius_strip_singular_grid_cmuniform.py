"""Uniform short spectral quotients, with rational and shorter-period controls."""

from functools import cache

from quadratic_line_radius_strip_singular_grid_cmslope import (
    add, digit, eigenpair, mult, power, scaled_table,
)


def check(gap, count):
    bits = 4*gap+1
    mask = (1 << bits)-1
    table = scaled_table(2*(count+gap-1)+bits+1, bits)

    @cache
    def root(i):
        return eigenpair(i, bits, table)

    rows = []
    for i in range(count):
        base = mult(root(i), (1 | (1 << gap) | (1 << (3*gap)), 0), mask)
        inverse = power(base, 3*(1 << bits.bit_length())-1, bits)
        assert mult(base, inverse, mask) == (1, 0)
        error = add(mult(root(i+gap), inverse, mask), (1, 0))
        first = 4*gap-2
        assert not (error[0] | error[1]) & ((1 << first)-1)
        row = tuple(digit(error, first+j) for j in range(3))
        assert row[:2] == (2+i%2, (gap.bit_length()-1)%2)
        rows.append(row)
    assert all(row == rows[i%4] for i, row in enumerate(rows))
    wrong = sum(row != rows[i%2] for i, row in enumerate(rows))
    assert wrong
    rational = 0
    if count >= gap:
        for denominator in (3, 5, 7, 9, 13):
            for numerator in range(-denominator, denominator+1):
                lift = numerator*pow(denominator, -1, gap) % gap
                assert rows[lift] == rows[numerator*pow(denominator, -1, 4) % 4]
                rational += 1
    print("Gap, starts, first four, period-two failures, rational checks",
          gap, count, rows[:4], wrong, rational)


if __name__ == "__main__":
    check(4, 12)
    check(8, 12)
    check(16, 4)
