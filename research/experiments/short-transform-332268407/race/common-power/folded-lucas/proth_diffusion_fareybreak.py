"""Exact weighted counts for K(a)+b(b+S) modulo a power of two."""

from cmath import exp
from math import gcd, pi, sin
from random import Random
from time import process_time


def triangle(length, period, x):
    """Number of ordered pairs whose difference is x modulo period."""
    d, r = divmod(length, period)
    x %= period
    return d * (length + r) + max(0, r - x) + max(0, r + x - period)


def kernel(a):
    return a * (29 * a + 1) // 2


def powers(n):
    s1 = n * (n - 1) // 2
    return s1, s1 * (2 * n - 1) // 3, s1 * s1


def moments(n, period, slope, intercept):
    """Sum f, jf, j²f, f², jf², f³ for f=floor((slope*j+intercept)/period)."""
    stack = []
    while True:
        d, slope = divmod(slope, period)
        c, intercept = divmod(intercept, period)
        height = (slope * (n - 1) + intercept) // period
        stack.append((n, d, c, height))
        if not height:
            break
        n = height
        intercept = period + slope - 1 - intercept
        period, slope = slope, period

    f = jf = j2f = f2 = jf2 = f3 = 0
    for n, d, c, h in reversed(stack):
        s1, s2, s3 = powers(n)
        # Sum horizontal threshold intervals for the proper fractional part.
        a = n * h - f
        b = s1 * h - (f2 - f) // 2
        e = s2 * h - (2 * f3 - 3 * f2 + f) // 6
        g = n * h**2 - 2 * jf - f
        k = s1 * h**2 - (2 * jf2 + f2 - 2 * jf - f) // 2
        r = n * h**3 - 3 * j2f - 3 * jf - f
        # Restore the removed affine part d*j+c.
        f = a + d * s1 + c * n
        jf = b + d * s2 + c * s1
        j2f = e + d * s3 + c * s2
        f2 = g + 2 * (d * b + c * a) + d**2 * s2 + 2 * d * c * s1 + c**2 * n
        jf2 = k + 2 * (d * e + c * b) + d**2 * s3 + 2 * d * c * s2 + c**2 * s1
        f3 = (r + 3 * (d * k + c * g) + 3 * (d**2 * e + 2 * d * c * b + c**2 * a)
              + d**3 * s3 + 3 * d**2 * c * s2 + 3 * d * c**2 * s1 + c**3 * n)
    return f, jf, j2f, f2, jf2, f3


def weighted_triangle(n, period, length, slope, start, rate, base):
    """Sum (base+rate*j) times the periodized triangle at start+slope*j."""
    # The second difference of x(x-period) at ±length cancels the
    # polynomial terms, leaving only these quotient moments.
    total = 0
    for shift, sign in ((0, 2), (-length, -1), (length, -1)):
        offset = start + shift
        f, jf, j2f, f2, jf2, _ = moments(n, period, slope, offset)
        first = base * f + rate * jf
        mixed = base * jf + rate * j2f
        second = base * f2 + rate * jf2
        total += sign * (period * (first + second) - 2 * (offset * first + slope * mixed))
    assert total % 2 == 0
    return total // 2


def even_root(target, period):
    """K(2x)=x+58x² permutes all residues modulo period."""
    x = 0
    bit = 1
    while bit < period:
        if (x + 58 * x * x - target) & bit:
            x += bit
        bit <<= 1
    return 2 * x


def split(u, s, exponent):
    """Return total weighted hits and the cross term scaled by q/2."""
    length = s << (u - 2)
    width = 2 * length
    q = 1 << exponent
    period_b = q // 2
    block = 1 << ((exponent + 1) // 2)
    high = q // block
    assert exponent >= 2 and high % 2 == 0
    reflection = -pow(29, -1, 2 * block)
    total = marginal = 0
    for low_b in range(block):
        # B=b+width runs in [0,q/2), with the weight centered at width.
        target = width**2 - low_b**2
        even = even_root(target, block)
        knots = {0, high // 2}
        for point in (width % period_b, 2 * width % period_b):
            knots.add((point - low_b + block - 1) // block)
        cuts = sorted(knots)
        runs = []
        for left, right in zip(cuts, cuts[1:]):
            x = low_b + left * block - width
            base = triangle(width, period_b, x)
            rate = triangle(width, period_b, x + block) - base
            if base or (right - left > 1 and rate):
                runs.append((left, right - left, rate, base))

        for low_a in (even, (reflection - even) % (2 * block)):
            inv = pow(58 * low_a + 1, -1, high)
            intercept = (target - kernel(low_a)) // block * inv % high
            slope = -2 * low_b * inv % high
            origin = low_a + 2 * block * intercept
            stride = 2 * block * slope
            repeats = gcd(slope, high)
            row = repeats // 2 * triangle(length, 2 * block * repeats, origin)
            marginal += row
            if width % period_b == 0:
                total += row * (width**2 // period_b)
                continue
            for left, size, rate, base in runs:
                total += weighted_triangle(size, 2 * q, length, stride,
                                           origin + stride * left, rate, base)
    return total, period_b * total - width**2 * marginal


def direct(u, s, exponent):
    length = s << (u - 2)
    width = 2 * length
    q = 1 << exponent
    by_a = [0] * q
    for a in range(2 * q):
        by_a[kernel(a) % q] += triangle(length, 2 * q, a)
    total = marginal = 0
    for b in range(q // 2):
        value = by_a[-b * (b + 2 * width) % q]
        marginal += value
        total += value * triangle(width, q // 2, b)
    return total, q // 2 * total - width**2 * marginal


def stationary(exponent, width, i, h):
    """Stationary phase and odd denominator by one dyadic root."""
    q = 1 << exponent
    ratio = h * pow(i, -1, 8 * q) % (8 * q)
    value = (1 + 232 * width**2) * pow(1 + 232 * ratio**2, -1, 8 * q)
    root = 1
    # Choose D = 1 mod 4, lifting in doubled precision.
    bits = 3
    while bits < exponent + 3:
        bits = min(2 * bits - 2, exponent + 3)
        modulus = 1 << (bits - 1)
        root = (root + ((value - root**2) // 2) * pow(root, -1, modulus)) % modulus
    assert (root**2 - value) % (8 * q) == 0 and root % 4 == 1
    x = ((root - 1) // 4) * pow(29, -1, q) % q
    b = root * ratio % (q // 2)
    assert (x + 58 * x**2 + b**2 - width**2) % q == 0
    return (i * x + 2 * h * b) % q, root


def mode_terms(exponent, width, i, h):
    """Pairs of (phase modulo q, integer multiplicity) for the whole sum."""
    phase, root = stationary(exponent, width, i, h)
    q = 1 << exponent
    d = 1 << (exponent // 2 - 1)
    if exponent % 2 == 0:
        return ((phase, d), ((phase - i * (q // 4)) % q, d))
    return (((phase - i * pow(root, -1, 8) * (q // 8)) % q, 2 * d),)


def mode_checks():
    checks = 0
    for exponent in range(4, 11):
        q = 1 << exponent
        half = q // 2
        # Invert K(2x) by a direct permutation, independently of the lift.
        lookup = {kernel(2 * x) % q: x for x in range(q)}
        assert len(lookup) == q
        for width in (0, 1, 4, 3 * q // 4):
            xs = [lookup[(width**2 - b**2) % q] for b in range(half)]
            for i in (-7, -3, 1, 3, 5):
                for h in (-4, -1, 0, 1, 3):
                    residual = [0] * q
                    for b, x in enumerate(xs):
                        residual[(i * x + 2 * h * b) % q] += 1
                    for phase, amount in mode_terms(exponent, width, i, h):
                        residual[phase] -= amount
                    assert residual[:half] == residual[half:]
                    checks += 1
    print("Exact cyclotomic mode checks", checks)


def approximation(u, s, exponent, cutoff):
    """Floating-point control on small q for J_q / M^(5/2)."""
    q = 1 << exponent
    p = 2 * q
    m = q // 2
    length = s << (u - 2)
    width = 2 * length
    inv = pow(29, -1, p)
    bound_a = min(cutoff, p // 2)
    bound_b = min(cutoff, m // 2)

    def phase(x, modulus):
        return exp((2j * pi / modulus) * (x % modulus))

    def weight(k, size, modulus):
        return (sin(pi * ((k * size) % modulus) / modulus) /
                sin(pi * k / modulus))**2 / modulus

    def z(i, h):
        return sum(amount * phase(f, q) for f, amount in mode_terms(exponent, width, i, h))

    total = 0j
    for i in range(-bound_a, bound_a + 1):
        if i % 2 == 0:
            continue
        first = weight(i, length, p)
        reflect = phase(-i * inv, p)
        for h in range(-bound_b, bound_b + 1):
            if h == 0 or h == m // 2:
                continue
            second = weight(h, width, m) * phase(-h * width, m)
            total += first * second * (z(i, h) + reflect * z(-i, h))
    assert abs(total.imag) < 1e-10 * m**2.5
    return total.real / m**2.5


def approximation_checks():
    for exponent in range(4, 8):
        u = max(3, exponent - 2)
        for s in (1, 3, 7):
            measured = approximation(u, s, exponent, 1 << exponent)
            scaled = direct(u, s, exponent)[1] - direct(u, s, exponent - 1)[1]
            assert abs(measured - scaled / (2**(exponent - 1))**3.5) < 1e-12
    print("Full Fourier reconstructions", 12)
    # Use the same exact value for successively larger cutoffs.
    exponent = 18
    u = exponent - 1
    m = 1 << u
    target = split(u, 3073, exponent)[1] / m**3.5
    for cutoff in (4, 8, 16, 32):
        measured = approximation(u, 3073, exponent, cutoff)
        assert abs(measured - target) <= 2 / cutoff
        print("Cutoff, normalized J, absolute error", cutoff,
              round(measured, 10), round(abs(measured - target), 10))


def controls():
    rng = Random(20261217)
    for _ in range(256):
        n = rng.randrange(1, 90)
        period = rng.randrange(1, 90)
        slope = rng.randrange(-500, 500)
        offset = rng.randrange(-500, 500)
        vals = [(slope * j + offset) // period for j in range(n)]
        indices = ((0, 1), (1, 1), (2, 1), (0, 2), (1, 2), (0, 3))
        expected = tuple(sum(j**r * val**k for j, val in enumerate(vals)) for r, k in indices)
        assert moments(n, period, slope, offset) == expected

    checks = 0
    for u in range(3, 9):
        for s in (1, 3, 7, 17):
            for exponent in range(2, 13):
                actual = split(u, s, exponent)
                assert actual == direct(u, s, exponent)
                if exponent <= u:
                    assert actual[1] == 0
                checks += 1
    print("Moment and full-count checks", 256, checks)
    literal = 0
    for u in (3, 4, 5):
        for s in (1, 3):
            length = s << (u - 2)
            for exponent in (u + 1, 2 * u + 6):
                expected = sum(
                    (length - abs(a)) * (2 * length - abs(b))
                    for a in range(1 - length, length)
                    for b in range(1 - 2 * length, 2 * length)
                    if (kernel(a) + b * (b + 4 * length)) % (1 << exponent) == 0
                )
                assert split(u, s, exponent)[0] == expected
                literal += 1
    print("Literal displacement checks", literal)


def symmetries():
    folds = sums = 0
    for u in range(4, 9):
        for v in range(1, min(3, u - 2) + 1):
            period = 1 << (v + 3)
            scale = 1 << (u + v - 1)
            cross = {}
            increments = {}
            for s in range(1, period, 2):
                value = direct(u, s, u + v)[1]
                previous = direct(u, s, u + v - 1)[1]
                cross[s] = value
                increments[s] = value - previous
                assert value == direct(u, s + period, u + v)[1]
                folds += 1
            by_residue = {}
            for s, value in cross.items():
                assert value == cross[-s % period]
                pair = (period // 2 - s) % period
                reduced = min(s % (1 << v), -s % (1 << v))
                combined = increments[s] + increments[pair]
                assert combined == by_residue.setdefault(reduced, combined)
                sums += 1
            if v == 1:
                assert all(c % scale == 0 for c in cross.values())
                print("First break", u, [cross[s] // scale for s in (1, 3, 5, 7)])
    print("Period and complementary-sum checks", folds, sums)


def benchmark():
    for exponent in (14, 16, 18):
        args = exponent - 1, 3073, exponent
        start = process_time()
        fast = split(*args)
        middle = process_time()
        plain = direct(*args)
        end = process_time()
        assert plain == fast
        print("log2(q), split and direct CPU", exponent, round(middle-start, 5),
              round(end-middle, 5), "cross", fast[1] >> (exponent - 1))


if __name__ == "__main__":
    start = process_time()
    controls()
    symmetries()
    mode_checks()
    approximation_checks()
    benchmark()
    print("CPU seconds", round(process_time()-start, 4))
