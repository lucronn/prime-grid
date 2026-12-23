"""Finite controls for the fixed top vectors and their rotated cusp witnesses."""

from math import gcd, isqrt

from primitive import multiply
from quadratic_line_radius_strip_singular_pascal import section, step
from quadratic_line_radius_strip_singular_section import normalized_phi, unit_power
from smooth import row_rank


def marker(n):
    count = 0
    for v in range(1, isqrt(n//4)+1, 2):
        u = isqrt(n-4*v*v)
        count += u % 2 and u*u+4*v*v == n
    return count % 2


def polar_from_squares(r, width):
    # Invert x -> x U(x)^8 by a constant term. Its logarithmic derivative is one.
    triangular = sum(1 << (n*(n+1)//2) for n in range(isqrt(2*width)+1)
                     if n*(n+1)//2 < width)
    projected = sum(marker(1+(4+8*j)*r) << j for j in range(width))
    power = -4-pow(r, -1, width)
    mask = (1 << width)-1
    value = multiply(projected, unit_power(triangular, power, width-1)) & mask
    advance = unit_power(triangular, -8, width-1)
    result = 0
    for j in range(width):
        result |= value & (1 << j)
        value = multiply(value, advance) & mask
    return result


def compressed_prefix(height, width):
    r = 3**height
    block = 1 << (24*r*width).bit_length()
    L = block*pow(block, -1, r)
    b = (L-16)//24
    edges = []
    for i in range(height-1):
        q = 1-i % 2
        next_b, residue = divmod(b-q, 3)
        edges.append((-b-1, 2-q, residue))
        b = next_b
    degree = width-1
    for _, _, residue in reversed(edges):
        degree = 3*degree+residue
    bits = 3
    for exponent, numerator, residue in edges:
        bits = step(bits, degree, exponent, numerator, residue)
        degree //= 3
    assert degree == width-1
    return bits


def ranks(bits, width):
    return [row_rank(section(bits, stride, a) for a in range(stride))
            for stride in (2, 4, 8) if stride*stride <= width]


def compare(height, width):
    r = 3**height
    polar = polar_from_squares(r, width)
    compressed = compressed_prefix(height, width)
    mask = (1 << width)-1
    changed = 0
    for i in reversed(range(width)):
        changed = (multiply(changed, 30) ^ ((polar >> i) & 1)) & mask
    exponent = (5+3*pow(r, -1, 8*width))//8
    assert compressed == multiply(changed, unit_power(3, exponent, width-1)) & mask
    print("h, width, unit errors, ranks polar / compressed",
          height, width, (compressed ^ changed).bit_count(),
          ranks(polar, width), ranks(compressed, width))


def diagonal():
    count = 0
    for j in range(1, 7):
        r = 3**j
        images = set()
        for a in range(1, r):
            if a % 3:
                inverse = pow(a, -1, r)
                c = inverse*inverse % r
                images.add(c)
                assert (c*a*a) % r == 1
                count += 1
        assert images == set(range(1, r, 3))
    print("diagonal multipliers", count)


def witnesses(height):
    r = 3**height
    W = 1
    count = 0
    while 468*W*W < r:
        for i in range(1, W+1):
            w = next(u for u in range(1, 6*W+1, 2)
                     if gcd(u, 39) == 1 and (13*u*u-1+(8*i-4)*r) % (8*W) == 0)
            n = 13*w*w
            assert n < r and n % 3 == 1 and marker(n)
            count += 1
        W *= 2
    print("height, witness classes, maximum width", height, count, W//2)


def production():
    h, k, columns = 42_000_000, 33_000_000, 232_500_000
    assert (1 << 158) < 3**100 and 3**500 < (1 << 793)
    lower = 158*h//100
    upper = 793*h//500
    assert h % 2 == 0 and h <= 69_863_447
    assert 9+2*k < lower
    # (6D+5)r²D² < 8r²D³ for D = 8 W.
    sturm = 3+2*upper+3*(k+3)
    assert sturm < columns
    assert columns+k+upper < 332_192_822
    assert columns+k+upper+4 < 332_192_789+37
    print("log2 r bounds, Sturm bit ceiling, prefix bits, rank exponent",
          lower, upper, sturm, columns+k, k)
    # Smaller common cut also contained in the final neighboring query.
    h, k, columns = h//3, k//3, columns//3
    lower, upper = lower//3, upper//3
    assert 9+2*k < lower and 3+2*upper+3*(k+3) < columns
    assert 3*upper+4*(k+3)+2 < 332_192_789
    assert 3**53 > 1 << 84
    endpoint = ((69_863_447-h)//53)*84
    assert endpoint > k+columns+4
    print("last endpoint lower exponent, common prefix bits, rank exponent",
          endpoint-4, k+columns, k)
    assert columns+k+upper < 332_192_789
    assert 3*upper+4*(k+3)+2 < 332_192_789


def product_check(height):
    r = 3**height
    e = 27
    mask = (1 << e)-1
    polar = polar_from_squares(r, 32) & mask
    unit = normalized_phi(3, e-1)
    triangular = sum(1 << (i*(i+1)//2) for i in range(7))
    arg = (unit_power(triangular, 8, e-1) << 1) & mask
    projected = sum(marker(1+(4+8*j)*r) << j for j in range(e))
    monomials = [projected]
    for _ in range(15):
        monomials.append(multiply(monomials[-1], arg) & mask)
    checks = misses = dropped = naive = 0
    for b in (1, 9, 33):
        both = multiply(polar, unit_power(unit, b, e-1)) & mask
        dropped += (both ^ polar).bit_count()
        scale = 4+pow(r, -1, 32)+e*b
        pulled = [unit_power(triangular, scale+8*j, e-1-j) << j for j in range(e)]
        for W in (2, 4, 8):
            sigma = ((-pow(r, -1, 8*W)-4-e*b) % (8*W))//8
            for choice in range(1, 1 << W):
                data = test = 0
                for a in range(W):
                    if choice & (1 << a):
                        j = sigma+W-a
                        test ^= both << j
                        data ^= monomials[j]
                expected = section(test & mask, W, sigma)
                actual = section(data, W, sigma)
                assert (expected & -expected) == (actual & -actual)
                naive += expected != actual
                changed = 0
                for j in range(sigma, e, W):
                    if test & (1 << j):
                        changed ^= pulled[j]
                assert section(changed, W, sigma) == actual
                checks += 1
                misses += not actual
    print("height, product projections, zero, direct omission errors, unscaled errors",
          height, checks, misses, dropped, naive)


if __name__ == "__main__":
    diagonal()
    for h in (2, 4, 6, 8):
        compare(h, 32 if h == 8 else 128)
    for h in (6, 8, 10, 12):
        witnesses(h)
    production()
    for h in (2, 4, 6):
        product_check(h)
