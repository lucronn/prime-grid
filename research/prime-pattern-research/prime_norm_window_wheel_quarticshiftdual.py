"""Check the two-sign field hypotheses and common-shift TF18 supply."""

from decimal import localcontext
from fractions import Fraction
from itertools import product
from math import isqrt, lcm, log, prod
from pathlib import Path
from tempfile import TemporaryDirectory

import prime_norm_window_wheel_quarticdual as dual
import prime_norm_window_wheel_quarticshift as shift
from prime_norm_window_wheel_quarticindex import discriminant


def trace(q, b, c, n):
    # Multiply a basis successively by Y in the monic quartic quotient.
    value = 0
    for j in range(4):
        row = [int(i == j) for i in range(4)]
        for _ in range(n):
            a0, a1, a2, a3 = row
            row = [-a3, a0+c*a3, a1-b*a3, a2+q*a3]
        value += row[j]
    return value


def odd_power():
    assert 16**4 > 16**3+239*16**2+1 and 16**4 > 239*16**2+16+1
    assert 4**5*16 < 7**5 and 4**5*16**2 < 13**5
    for q in (-5, 5):
        possible = [b for b in range(-19, 20) if abs(25-2*b) < 13 and b%5 == 0]
        assert possible == [10, 15]
        for b, value in zip(possible, (Fraction(26, 3), 13)):
            assert trace(q, b, (q//5)*value, 5) == 0
            assert abs(value) > 7
    assert 4**7*16 < 7**7 and 4**7*16**3 < 15**7
    assert 2**7*16**2 < 5**7 and 2**11*16**2 < 4**11 and 2**17*16**2 < 3**17
    for b in range(-4, 5):
        assert trace(0, b, -1, 7) == 7*(1-b*b)
        if abs(b) == 1:
            assert trace(-1, b, 0, 7) == -8
    for p in (11, 13):
        sums = [trace(0, b, -1, p) for b in range(-3, 4)]
        assert all(z or b == -1 for b, z in enumerate(sums, -3))
        print("trace", p, sums)
    for b, k in ((-2, 5), (0, 128), (1, 14), (2, 5)):
        z = trace(0, b, -1, k)
        assert abs(z)**17 > 4**17*16**k
        print("large-power obstruction", b, k, z)


def panel():
    values = [v for v in range(-239, 240) if v not in (-3, -2, -1, 0, 2)]
    rows = {(v, s) for v, s in product(values, (-1, 1)) if (v+s)%3 != 1}
    assert len(rows) == 633 and sum((v+s)%3 == 2 for v, s in rows) == 316
    delta = [discriminant(v) for v in values]
    assert all(isqrt(d)**2 < d < 2**36 for d in delta)
    print("multipliers, discriminant endpoints", len(values), min(delta), max(delta))
    start = 83048202
    assert 115_000_000 < (2*start-1)*log(2)
    assert (2*(start+53*4096-1)+1)*log(2) < 117_000_000
    powers = shift.census()
    wheel = prod(p**e for p, e in powers.items())
    period = lcm(*(p-1 for p in dual.witnesses.BASES))
    assert period == 480720240 and wheel%period == 0
    for v, s in rows:
        if (v+s)%3:
            outputs = {(y**4+s*y**3+v*y*y+1)%5 for y in range(1, 5)}
            assert outputs & {2, 3}
    print("witness period", period)
    return rows, powers


def translated(widths, powers):
    rows = shift.metadata(powers)
    with TemporaryDirectory(prefix="quartic-shift-dual-") as tmp:
        binary = dual.even.compile_binary(Path(tmp), "shift", "-DDUAL_SIGNS")
        shift.arc_tests(binary)
        shift.diagnose(binary, widths, rows, dual=True)


def replay():
    odd_power()
    rows, powers = panel()
    widths, _ = dual.physical()
    assert set(widths) == rows
    translated(widths, powers)


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 60
        replay()
