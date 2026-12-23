"""Recover Gaussian coordinates from a short arc and low bits, using integer arithmetic."""

from math import isqrt


def inverse_square_root(t, bits):
    """Return y with t*y² = 1 mod 2^(bits+1), storing only y mod 2^bits."""
    assert bits >= 3 and t % 8 == 1
    y = 1
    known = 2
    while known < bits:
        known = min(bits, 2 * known - 1)
        modulus = 1 << known
        y = (y * (3 - (t % (2 * modulus)) * y * y) // 2) % modulus
    assert (t * y * y - 1) % (2 << bits) == 0
    return y


def shortest(slope, modulus, direction, precision):
    """Gauss reduction in the metric defined by the estimated normal and tangent."""
    p, q = direction

    def embed(vector):
        u, w = vector
        return p * u + q * w, (p * w - q * u) << precision

    first = (1, slope)
    second = (0, modulus)
    while True:
        x, y = embed(first)
        r, s = embed(second)
        norm = x * x + y * y
        if r * r + s * s < norm:
            first, second = second, first
            continue
        dot = x * r + y * s
        if 2 * abs(dot) <= norm:
            assert norm <= (2 << precision) * (p * p + q * q) * modulus
            return first
        multiple = (2 * dot + norm) // (2 * norm)
        second = (second[0] - multiple * first[0], second[1] - multiple * first[1])


def nearest_lift(residue, modulus, square, divisor):
    """Nearest lift to sqrt(square/divisor), by an exact midpoint test."""
    base = isqrt(square // divisor)
    below = base - (base - residue) % modulus
    midpoint = 2 * below + modulus
    if midpoint < 0 or 4 * square > divisor * midpoint**2:
        return below + modulus
    return below


def in_arc(n, point, direction, precision):
    if not precision:
        return True
    a, b = point
    p, q = direction
    dot = a * p + b * q
    scale = 1 << (2 * precision)
    return dot > 0 and (2 * scale * dot)**2 >= n * (p*p + q*q) * (2 * scale - 1)**2


def recover(n, bits, low, precision, direction):
    """All (A,B) with A odd, B mod 2^bits = low, and the given direction bound."""
    assert n > 1 and n % 8 == 1
    assert bits == 0 or bits >= 3
    assert 0 <= low < 1 << bits and low % 4 == 0
    assert precision >= 0 and direction != (0, 0)
    scale = 1 << bits
    modulus = max(1, scale // 2)
    period = scale * modulus
    if precision:
        assert (scale**2 * modulus << (3 * precision)) > 18 * n
    else:
        assert scale**2 * modulus > 8 * n
        direction = (1, 0)
    p, q = direction
    roots = (0,)
    if bits:
        inverse = inverse_square_root(n - low*low, bits)
        roots = (inverse, -inverse)
    answers = set()
    for y in roots:
        a0 = ((n - low*low) * y) % scale
        slope = (low * y) % modulus
        u, w = shortest(slope, modulus, direction, precision)
        normal = p*u + q*w
        if normal < 0:
            u, w, normal = -u, -w, -normal
        scalar = u * y % modulus
        assert (u - scalar*a0) % modulus == (w - scalar*low) % modulus == 0
        residue = scalar * ((n + a0*a0 + low*low) // 2)
        residue += (u - scalar*a0)*a0 + (w - scalar*low)*low
        center_square = n * normal**2 if precision else 0
        height = nearest_lift(residue % period, period, center_square, p*p + q*q)
        length = u*u + w*w
        residual = n * length - height**2
        if residual < 0:
            continue
        cross = isqrt(residual)
        if cross**2 != residual:
            continue
        for z in (cross, -cross):
            a, rem_a = divmod(u*height - w*z, length)
            b, rem_b = divmod(w*height + u*z, length)
            if rem_a or rem_b or a % 2 == 0 or b % scale != low:
                continue
            if in_arc(n, (a, b), direction, precision):
                assert a*a + b*b == n
                answers.add((a, b))
    return answers


def coarse_direction(n, point, precision):
    """Round each normalized component to a multiple of 2^(-precision-1)."""
    p, q = point
    scale = 2 << precision

    def rounded(value):
        magnitude = nearest_lift(0, 1, (scale * value)**2, n)
        return magnitude if value >= 0 else -magnitude

    direction = rounded(p), rounded(q)
    assert in_arc(n, point, direction, precision)
    return direction


def threshold(n, multiplier):
    """Least b with 2^(3b) strictly above multiplier*n."""
    return ((multiplier * n).bit_length() + 2) // 3


def direct(n):
    points = set()
    for a in range(1, isqrt(n) + 1, 2):
        b = isqrt(n - a*a)
        if a*a + b*b == n:
            points.update(((a, b), (a, -b), (-a, b), (-a, -b)))
    return points


def check_small():
    counts = [0, 0, 0]
    for n in range(17, 10_000, 24):
        points = direct(n)
        bits = threshold(n, 16)
        for low in range(0, 1 << bits, 4):
            expected = {t for t in points if t[1] % (1 << bits) == low}
            assert recover(n, bits, low, 0, (1, 0)) == expected
            counts[0] += 1
        for bits, total in ((0, threshold(n, 18)), (3, threshold(n, 36))):
            precision = total - bits
            for target in points:
                direction = coarse_direction(n, target, precision)
                low = target[1] % (1 << bits)
                expected = {t for t in points if t[1] % (1 << bits) == low
                            and in_arc(n, t, direction, precision)}
                assert target in expected
                assert recover(n, bits, low, precision, direction) == expected
                counts[1 if not bits else 2] += 1
    return counts


def check_proth():
    """Generate exact test inputs by Proth and Cornacchia, then erase coordinate bits."""
    for m, j in ((16, 1), (32, 1), (64, 22), (128, 42), (256, 38), (512, 331)):
        v = 6*j + 1
        n = 1 + ((25*v) << m)
        assert 25*v < 1 << m and isqrt(v)**2 != v
        root = pow(3, (n-1)//4, n)
        assert root*root % n == n-1
        x, y = n, min(root, n-root)
        while y*y > n:
            x, y = y, x % y
        other = isqrt(n - y*y)
        a, b = (y, other) if y % 2 else (other, y)
        assert a*a + b*b == n and a % 2 and b % 4 == 0
        total = threshold(n, 36)
        runs = 0
        for bits in range(3, total):
            direction = coarse_direction(n, (a, b), total - bits)
            result = recover(n, bits, b % (1 << bits), total - bits, direction)
            assert (a, b) in result
            runs += 1
        print("m, j, modulus bits, precision sum, mixed splits", m, j, n.bit_length(), total, runs)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("run with assertions enabled")
    print("low, direction, mixed cases", check_small())
    check_proth()
    print("target low, direction, mixed bit caps",
          *[(332_192_839 + k.bit_length() + 2) // 3 for k in (16, 18, 36)])
