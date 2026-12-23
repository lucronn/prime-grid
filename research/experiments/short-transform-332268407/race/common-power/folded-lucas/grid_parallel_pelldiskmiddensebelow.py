"""Exact vanishing just below the dense T^5 split and a square-class check."""

from math import isqrt
from time import process_time

import gmpy2 as g
from flint import ctx

from grid_parallel_pelldiskmiddense import SIZE, Q
from proth_eta_decode import symmetric

MAX_K = 1 + 30 * (SIZE - 1)
WIDTH = 1_000_000


def possible(d, max_k=MAX_K):
    """Necessary w conditions at a = q/4 + d for nonnegative d."""
    radius = isqrt(25 * max_k >> (4 * d + 2))
    values = [
        w
        for w in range(-radius, radius + 1)
        if w % 8 == 3 and w % 5 in (0, 1, 4) and w % 3 != 2
    ]
    return radius, values


def square_class(w):
    for s in range(isqrt(abs(w)), 0, -1):
        if w % (s * s) == 0:
            return w // (s * s)


def root(d, bits):
    """Lift the root 1 mod 4 of d, unique modulo 2**(bits-1)."""
    if bits == 3:
        assert d % 8 == 1
        return g.mpz(1)
    n = (bits + 3) // 2
    low = root(d, n)
    width = bits - n
    diff = (d - low * low) >> n
    # The inverse of low modulo 2**width is low/d. Divide by the
    # small signed d after adding a multiple of 2**width.
    product = g.f_mod_2exp(diff * low, width)
    scale = -int(product % abs(d)) * pow(2, -width, abs(d)) % abs(d)
    quotient = g.divexact(product + (g.mpz(scale) << width), d)
    high = g.f_mod_2exp(quotient, width)
    assert g.f_mod_2exp(high * low - diff, width) == 0
    return low + (high << (n - 1))


def witness(rho, precision, s_bits, z_bits):
    """Find and check a rational separating the root from all short ratios."""
    assert 0 <= rho < g.mpz(1) << precision
    for j in range(2 * s_bits + 96, 2 * s_bits + 32, -1):
        assert j <= precision and j + z_bits <= precision + s_bits
        prefix = rho >> (precision - j)
        try:
            e, v = symmetric(int(prefix), 1 << j)
        except ValueError:
            continue
        e, v = g.mpz(e), g.mpz(v)
        assert g.gcd(e, v) == 1
        assert g.f_mod_2exp(v * prefix - e, j) == 0
        slack = j - (abs(e) + 2 * v).bit_length() - s_bits
        if v > (g.mpz(1) << s_bits) and slack >= 0:
            return j, e.bit_length(), v.bit_length(), slack
    raise ArithmeticError("no certificate in the requested precision range")


def controls(classes):
    """Check small roots and enumerate every possible positive z and odd s."""
    s_bits, z_bits = 7, 15
    precision = s_bits + z_bits + 100
    modulus = 1 << (precision + 1)
    squares = {z * z for z in range(1, 1 << z_bits, 2)}
    for c in classes:
        d = -5 * c
        rho = root(d, precision + 1)
        assert rho % 4 == 1 and (rho * rho - d) % modulus == 0
        hits = [s for s in range(1, 1 << s_bits, 2) if d * s * s % modulus in squares]
        if c == -5:
            assert hits == list(range(1, 1 << s_bits, 2))
        else:
            witness(rho, precision, s_bits, z_bits)
            assert not hits
    print(
        "Control classes, odd s and odd z",
        len(classes),
        1 << (s_bits - 1),
        len(squares),
    )


def small_rows():
    """Independently scan x for three analogous layers at a shorter exponent."""
    size, q = 1 << 21, 44
    period = 1 << q
    limit = isqrt(5 * (1 + period * (1 + 30 * (size - 1))))
    assert limit // 2 < period // 8
    tested = hits = 0
    for d in (5, 6, 7):
        a = q // 4 + d
        allowed = set(possible(d, 1 + 30 * (size - 1))[1])
        radius = (limit + 1) >> (a + 2)
        if radius % 2 == 0:
            radius -= 1
        for r in range(-radius, radius + 1, 2):
            x = 1 + (r << (a + 2))
            if x % 10 not in (1, 9):
                continue
            tested += 1
            rhs = (5 + 5 * period - x * x) // 4
            inv = 1
            for bits in (4, 6, 10, 18, 34, q - 1):
                inv = inv * (3 - rhs * inv * inv) // 2 % (1 << bits)
            y = (rhs * inv + period // 8) % (period // 4) - period // 8
            assert (y * y - rhs) % (period // 2) == 0
            if y % 10 not in (1, 9):
                continue
            j, rem = divmod(x * x + 4 * y * y - 5 - 5 * period, 150 * period)
            if rem or not 0 <= j < size:
                continue
            t, rem = divmod(y - 1, 1 << a)
            assert rem == 0 and t % 2
            w, rem = divmod(r + t, 1 << (a - 1))
            assert rem == 0 and w in allowed
            z = 4 * r - t
            assert z * z + 5 * w + (w * w << (2 * a)) == (
                25 * (1 + 30 * j) << (q - 2 * a - 2)
            )
            hits += 1
    print("Small rows, tested and matched", tested, hits)


def main():
    ctx.threads = 1
    start = process_time()
    assert Q % 4 == 0 and MAX_K < 1 << 32
    u, m = Q // 4, Q // 2
    lower, upper = u - WIDTH, u + 7
    n = min(2 * lower, 2 * m - 2 * upper - 2)
    s_bits = WIDTH + 9
    z_bits = m - lower + 18
    precision = z_bits + s_bits + 100
    assert precision + 1 <= n and s_bits + 3 < z_bits
    assert (5 << 18).bit_length() <= m - 2
    classes = set()
    for offset in range(7, 2, -1):
        radius, values = possible(offset)
        current = {square_class(w) for w in values}
        print(
            "Offset, radius, w count, class count",
            offset,
            radius,
            len(values),
            len(current),
        )
        if offset >= 5:
            classes.update(current)
            print("Admissible w", values)
        else:
            print("Additional classes", len(current - classes))
    assert -5 in classes and len(classes) == 14
    controls(classes)
    small_rows()
    print(
        "Interval, n minimum, s bits, z bits, root precision",
        lower,
        upper,
        n,
        s_bits,
        z_bits,
        precision,
    )
    print("c, prefix bits, abs(e) bits, v bits, slack bits")
    for c in sorted(classes - {-5}):
        d = -5 * c
        rho = root(d, precision + 1)
        assert rho % 4 == 1
        print(c, *witness(rho, precision, s_bits, z_bits))
        del rho
    print("Three empty layers", u + 5, u + 6, u + 7)
    print("CPU seconds", round(process_time() - start, 3))


if __name__ == "__main__":
    main()
