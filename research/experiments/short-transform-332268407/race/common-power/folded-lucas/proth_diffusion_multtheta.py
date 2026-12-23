"""Collapse the theta congruence sums and bound binary sections of their divisor part."""

from math import isqrt
from time import process_time

from flint import ctx

from proth_diffusion_bands import rank
from proth_diffusion_bridge import L
from proth_diffusion_scalar import down, multiply, power, square
from proth_diffusion_sumhigh import theta
from proth_diffusion_trunc import root_units, section


def lambert(n, size):
    """Sum q^(nd) over positive d congruent to +/-1 modulo 32."""
    return sum(1 << (n*d) for a in (1, 31) for d in range(a, (size-1)//n+1, 32))


def corrected(slope, size):
    """Independently sum the restricted divisor series G_slope."""
    result = 0
    for n in range(1, isqrt((size-1)//slope)+1):
        degree = slope*n*n
        result ^= lambert(n, size-degree) << degree
    return result


def residues(slope, multiple, size):
    """One unary square sum per pair of opposite residues."""
    columns = [0]*(multiple//2+1)
    for n in range(1, size):
        r = min(n % multiple, -n % multiple)
        columns[r] ^= lambert(n, size)
    result = 0
    radius = isqrt((size-1)//slope)
    for r, column in enumerate(columns):
        factor = 0
        for j in range(-radius, radius+1):
            if (j-r) % multiple == 0:
                factor ^= 1 << (slope*j*j)
        result ^= multiply(column, factor, size)
    return result


def triangle(multiple, size):
    """Direct expansion with Q=q^16 and z=q, using the strict lower endpoint."""
    result = 0
    for n in range(multiple, size, multiple):
        for sign in (1, -1):
            j = n-int(sign < 0)
            while j >= int(sign < 0):
                degree = 16*(n*n-j*j)+sign*j
                if degree >= size:
                    break
                result ^= 1 << degree
                j -= 1
    return multiply(result, theta(16, 1, size), size)


def direct_unfold(slope, multiple, size):
    """Sum all noncentral lattice shifts with j nonzero."""
    result = 0
    for n in range(1, size):
        column = lambert(n, size)
        radius = isqrt((size-1-n)//slope)
        for j in range(-((radius-n)//multiple), (n+radius)//multiple+1):
            if j:
                result ^= column << (slope*(n-j*multiple)**2)
    return result % (1 << size)


def checks(size):
    triangular = unfolded = sectioned = 0
    for s in range(8):
        multiple = 1 << s
        expected = corrected(16, size) ^ residues(16, multiple, size)
        assert triangle(multiple, size) == expected
        triangular += size
        actual = direct_unfold(4, multiple, size)
        assert actual == corrected(4, size) ^ residues(4, multiple, size)
        unfolded += size
        for k in range(2*s+3):
            length = 1+(size-1)//(1 << k)
            if k <= s:
                expected = direct_unfold(4 << k, multiple >> k, length)
            else:
                h = 0
                for n in range(1, length):
                    h ^= lambert(n, length)
                expected = corrected(4 << k, length) ^ h
            assert actual == expected
            sectioned += length
            actual = down(actual)
    print("Triangle, unfolded, section coefficients", triangular, unfolded, sectioned)


def periodic(initial, count):
    """Select the exact symbolic state after count even sections."""
    states = [initial]
    while True:
        following = section(states[-1])
        if following in states:
            break
        states.append(following)
    start = states.index(following)
    period = len(states)-start
    print("Preperiod, period", start, period)
    assert count >= start
    return states[start+(count-start) % period]


def evaluate(rows):
    """Expand offset-one Laurent units through degree seven in the t coordinate."""
    result = 0
    for d, s, a, b, c, h in rows:
        term = 1
        for exponent, (order, unit) in zip((s, a, b, c, h), root_units(1, 8), strict=True):
            d += exponent*order
            term = multiply(term, power(unit, exponent, 8), 8)
        assert d >= 0
        result ^= term << d
    return result % 256


def algebraic():
    rows = periodic({(0, 1, 1, 1, -2, 8)}, L+1)
    # Multiply the even section by X_1^(-7) = t^(-7) A5^(-14).
    roots = {(d, s, a, b, c-14, h) for d, s, a, b, c, h in rows}
    assert evaluate(roots) >> 7 == 0

    rows = periodic({(0, 1, 0, 0, 0, 4), (5, 1, 0, 0, 2, 0)}, L+1)
    values = evaluate(rows)
    bits = [values >> j & 1 for j in (1, 3, 5, 7)]
    assert bits == [1, 0, 1, 1]
    print("Algebraic triangle and unfolded bits", 0, bits)


def growth(size, last):
    """Check the orders and ranks without the t-coordinate recurrence."""
    h = 0
    for n in range(1, size):
        h ^= lambert(n, size)
    x = (h ^ square(h)) % (1 << size)
    delta = sum(1 << (i*i) for i in range(1, isqrt(size-1)+1, 2))
    correction = (square(square(h)) ^ multiply(square(square(delta)), x, size)) % (1 << size)
    g = corrected(4, size)
    f = g ^ correction
    rows = []
    width = 1+(size-1)//(1 << last)
    for k in range(last+1):
        length = 1+(size-1)//(1 << k)
        assert g == corrected(4 << k, length)
        assert g & -g == 1 << ((4 << k)+1)
        if k >= 2:
            assert f == (h ^ g) % (1 << length)
        rows.append(f % (1 << width))
        f, g = down(f), down(g)
    assert rank(rows) == last+1
    print("Corrected independent sections, common coefficient count", len(rows), width)


def division():
    """Verify the seven numerator states used to remove the square series."""
    states = {(0, 0), (0, 2), (0, 3), (1, 0), (1, 1), (1, 2), (1, 3)}
    for d, s in states:
        for i in (0, 1):
            rows = section({(d+i, s+1, 0, 0, 0, 0)})
            assert len(rows) <= 1
            for degree, exponent, *others in rows:
                assert not any(others) and (degree, exponent) in states
    last = (L+1)//2
    assert last == 83_048_201 and 2*last == L+1
    print("Independent sections, weighted lower bound", last+1, (last+7)//7)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    checks(1024)
    algebraic()
    growth(8192, 5)
    division()
    print("CPU seconds", round(process_time()-start, 4))
