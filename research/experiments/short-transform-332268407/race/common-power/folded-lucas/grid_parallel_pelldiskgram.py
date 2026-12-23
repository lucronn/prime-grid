"""A Gram-matrix parametrization of the marked points on the shifted disk."""

from math import isqrt
from time import process_time

import gmpy2 as gmp
from flint import ctx, fmpz

from grid_parallel_pelldisk import SHIFT, M, T, build_z, fingerprint


def reduced_grams(r):
    """Strict reduced triples, before the unit trace condition is applied."""
    square = (r // 2) ** 2
    for c in range(1, isqrt(r * r // 3) + 1):
        for k in range(1, (c + 1) // 2):
            d, rem = divmod(square + k * k, c)
            if not rem and c < d and (c | d) & 1:
                yield c, k, d


def representations(r, a, grams):
    """Exhaust the symmetric matrices paired with each supplied Gram triple."""
    n = 1 + a * r * r
    assert 8 * (isqrt(n) + 2) < r * r and isqrt(a) ** 2 != a
    square = (r // 2) ** 2
    result = set()
    for c, k, d in grams:
        bound = (c + isqrt(c * c * n)) // (2 * square)
        for e in range(-bound, bound + 1):
            if not e:
                continue
            radicand = a * c * c - c * e - square * e * e
            if radicand < 0:
                continue
            root = isqrt(radicand)
            if root * root != radicand:
                continue
            for v in {root, -root}:
                f, remainder = divmod(k * e + v, c)
                if remainder:
                    continue
                g, remainder = divmod(-1 - d * e + 2 * k * f, c)
                if not remainder:
                    assert e * g - f * f == -a
                    result.add((c, k, d, e, f, g))
    return result


def dot(p, q):
    return p[0] * q[0] + p[1] * q[1]


def reduced_columns(r, w):
    """A basis of the full direction lattice, including even first entries."""
    half = r // 2
    p, q = (1, w), (0, half)
    while True:
        if dot(q, q) < dot(p, p):
            p, q = q, p
        c, k = dot(p, p), dot(p, q)
        shift = (2 * k + c) // (2 * c)
        if not shift:
            if k < 0:
                q = (-q[0], -q[1])
            return p, q
        q = (q[0] - shift * p[0], q[1] - shift * p[1])


def from_point(r, x, y):
    """Return the canonical pair (G,E) for a point in the strict range."""
    assert x % 4 == 1 and y > 0 and y % 4 == 0
    a, rem = divmod(x * x + y * y - 1, r * r)
    assert rem == 0
    w = y // 2 * pow((x + 1) // 2, -1, r // 2) % (r // 2)
    p, q = reduced_columns(r, w)
    c, k, d = dot(p, p), dot(p, q), dot(q, q)
    assert 0 < 2 * k < c < d and c * d - k * k == (r // 2) ** 2

    def evaluate(left, right):
        u, v = right
        image = ((x - 1) * u + y * v, y * u - (x + 1) * v)
        value, rem = divmod(dot(left, image), r * r // 2)
        assert not rem
        return value

    e, f, g = evaluate(p, p), evaluate(p, q), evaluate(q, q)
    assert e * g - f * f == -a and c * g + d * e - 2 * k * f == -1
    return c, k, d, e, f, g


def unit_columns(c, k, d):
    """Realize a positive determinant-one Gram matrix by integral columns."""
    assert c * d - k * k == 1
    shifts = []
    while c > 1:
        shift = (2 * k + c) // (2 * c)
        shifts.append(shift)
        c, k, d = d - 2 * shift * k + shift * shift * c, k - shift * c, c
    p, q = (1, 0), (k, 1)
    for shift in reversed(shifts):
        p, q = q, (p[0] + shift * q[0], p[1] + shift * q[1])
    return p, q


def realize(r, c, k, d):
    """Undo the index-r/2 enlargement after realizing the unimodular form."""
    if c % 2 == 0:
        assert d % 2
        q, p = realize(r, d, k, c)
        return p, q
    half = r // 2
    shift = k * pow(c, -1, half) % half
    inner = (k - shift * c) // half
    p, q = unit_columns(c, inner, (1 + inner**2) // c)
    q = (half * q[0] + shift * p[0], half * q[1] + shift * p[1])
    assert (dot(p, p), dot(p, q), dot(q, q)) == (c, k, d)
    return p, q


def to_point(r, form):
    """Recover the signed point without knowing its original direction lattice."""
    c, k, d, e, f, g = form
    (u, v), (w, z) = realize(r, c, k, d)
    x = 1 + 2 * (e * z * z - 2 * f * z * v + g * v * v)
    y = 2 * (-e * z * w + f * (z * u + v * w) - g * v * u)
    assert 1 + 2 * (e * w * w - 2 * f * w * u + g * u * u) == -x
    assert x * x + y * y == 1 + (f * f - e * g) * r * r
    return (x if x % 4 == 1 else -x), abs(y)


def direct_points(n):
    """Independent positive-y scan of the actual circle."""
    bound = isqrt(n)
    points = set()
    for x in range(-bound + (1 + bound) % 8, bound + 1, 8):
        square = n - x * x
        y = isqrt(square)
        if y and y * y == square:
            points.add((x, y))
    return points


def small_disks():
    totals = [0] * 6
    elapsed = [0.0, 0.0, 0.0]
    print("s, canonical Grams, labels, points, even shortest, marks, primes")
    for s, count in ((8, 5), (9, 5), (10, 64), (11, 32), (12, 16), (13, 8)):
        r = 1 << s
        offset = 4 if s % 2 == 0 else 6
        start = process_time()
        grams = tuple(reduced_grams(r))
        elapsed[0] += process_time() - start
        assert len(grams) == r // 8 - 1
        from_slopes = set()
        for w in range(2, r // 4, 2):
            p, q = reduced_columns(r, w)
            from_slopes.add((dot(p, p), dot(p, q), dot(q, q)))
        assert from_slopes == set(grams)
        points = even = marks = primes = 0
        for t in range(count):
            a = 15 + ((1 + 15 * t) << offset)
            n = 1 + a * r * r
            assert n % 240 == 17
            start = process_time()
            forms = representations(r, a, grams)
            elapsed[0] += process_time() - start
            start = process_time()
            expected = direct_points(n)
            elapsed[1] += process_time() - start
            assert len(forms) == len(expected)
            assert {from_point(r, x, y) for x, y in expected} == forms
            assert {to_point(r, form) for form in forms} == expected
            points += len(forms)
            even += sum(form[0] % 2 == 0 for form in forms)
            marked = len(forms) % 2
            marks += marked
            start = process_time()
            prime = bool(fmpz(n).is_prime())
            elapsed[2] += process_time() - start
            assert prime == (pow(3, (n - 1) // 2, n) == n - 1)
            if prime:
                assert marked
                primes += 1
        row = [len(grams), count, points, even, marks, primes]
        print(s, *row)
        totals = [a + b for a, b in zip(totals, row)]
    assert totals == [2010, 130, 104, 24, 26, 25]
    print("Totals", totals)
    print("Gram enumeration, direct circles, FLINT, CPU seconds", elapsed)


def odd_controls():
    for ell, k in ((31, 843), (63, 1803), (127, 86163)):
        r = 1 << (3 * ell + 1)
        x = 1 - (1 << (4 * ell + 1))
        y = (1 << (2 * ell + 1)) * (1 + (k << (2 * ell - 1)))
        a = ((k * k + 4) << (2 * ell - 2)) + k
        n = 1 + a * r * r
        w = 1 << (2 * ell)
        assert (y - (x + 1) * w) % r == 0 and r // 2 == (w << ell)
        assert n == x * x + y * y and n % 240 == 17 and a % 8 == 3
        assert r * r > a and pow(3, (n - 1) // 2, n) == n - 1
        # In this family c is even and the shortest direction is horizontal.
        form = from_point(r, x, y)
        assert form[0] == 1 << (2 * ell) and form[3] == -1 and to_point(r, form) == (x, y)
        print("Odd restriction, ell, k, prime bits, e", ell, k, n.bit_length(), form[3])


def nonsquare():
    z = build_z()
    bits = M - SHIFT
    assert bits == 2_097_152 and z % 8 == 1
    precision = 2
    inverse_root = gmp.mpz(1)
    while precision < bits:
        precision = min(2 * precision - 1, bits)
        modulus_bits = precision + 1
        low = gmp.f_mod_2exp(z, modulus_bits)
        square = gmp.f_mod_2exp(inverse_root**2, modulus_bits)
        product = gmp.f_mod_2exp(low * square, modulus_bits)
        inverse_root = gmp.f_mod_2exp(inverse_root * ((3 - product) // 2), precision)
    root = gmp.f_mod_2exp(z * inverse_root, bits - 1)
    root = min(root, (gmp.mpz(1) << (bits - 1)) - root)
    assert gmp.f_mod_2exp(root**2 - z, bits) == 0
    largest = z + ((1 + 15 * (T - 1)) << bits)
    assert root.bit_length() == 2_097_149 and gmp.isqrt(largest).bit_length() == 1_048_591
    assert root * root > largest
    print(
        "Least root bits, maximum integer root bits",
        root.bit_length(),
        gmp.isqrt(largest).bit_length(),
    )
    digest = fingerprint(root)
    assert digest == "1772b04a31efa93a629426bfde8fe41fd45419e7f7616197379f35f833a0b8ce"
    print("Least root SHA-256", digest)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the Gram checks")
    ctx.threads = 1
    nonsquare()
    odd_controls()
    small_disks()
