"""One Gaussian polynomial for a slope prefix across a whole Proth progression."""

from math import comb, isqrt
from time import process_time

from flint import ctx, fmpz, fmpz_mat, fmpz_poly

from proth_diffusion_walk import EXPONENT


def centered(value, modulus):
    return (value+modulus//2) % modulus-modulus//2


def residue(slope, modulus):
    inverse = pow(1+slope*slope, -1, modulus)
    return (centered((1-slope*slope)*inverse, modulus),
            centered(2*slope*inverse, modulus))


def address(x, y, modulus):
    half = modulus//2
    s = (y//2)*pow((x+1)//2, -1, half) % half
    return min(s, half-s)


def times(left, right):
    a, b = left
    c, d = right
    return a*c-b*d, a*d+b*c


def hasse_rows(z0, e, bits, order, degree, height):
    """Clear denominators of the Taylor coefficients at (-z0/B, -1/W)."""
    powers = [(1, 0)]
    for _ in range(degree):
        powers.append(times(powers[-1], (-z0[0], -z0[1])))
    for a in range(order):
        for b in range(order-a):
            row = []
            for i in range(degree+1):
                for j in range(height+1):
                    if i < a or j < b:
                        row.append((0, 0))
                        continue
                    weight = comb(i, a)*comb(j, b)*(-1)**(j-b)
                    weight <<= bits*(degree-i)+e*(height-j)
                    x, y = powers[i-a]
                    row.append((weight*x, weight*y))
            yield row


def certificate(e, label_bits, bits, slope, order, degree, height):
    """Return verified Gaussian coefficients, or None if the size test fails."""
    assert 3 <= bits <= e-1 and order > 0 and degree >= order
    z0 = residue(slope, 1 << bits)
    radius_bits = max(1, (e+label_bits+1)//2-bits+1)
    costs = [radius_bits*i+label_bits*j
             for i in range(degree+1) for j in range(height+1)]
    size = len(costs)
    lattice = fmpz_mat(2*size, 2*size+order*(order+1))
    for i, cost in enumerate(costs):
        lattice[2*i, 2*i] = lattice[2*i+1, 2*i+1] = 1 << cost
    penalty = (e*order+1)//2
    equations = list(hasse_rows(z0, e, bits, order, degree, height))
    for k, row in enumerate(equations):
        j = 2*(size+k)
        for i, (x, y) in enumerate(row):
            lattice[2*i, j] = lattice[2*i+1, j+1] = x << penalty
            lattice[2*i, j+1] = y << penalty
            lattice[2*i+1, j] = -(y << penalty)
    reduced = lattice.lll()
    for row in reduced.tolist():
        if any(row[2*size:]):
            continue
        norm = sum(abs(value) for value in row[:2*size])
        if norm*norm >= 1 << (e*order):
            continue
        coeffs = [(int(row[2*i]) >> cost, int(row[2*i+1]) >> cost)
                  for i, cost in enumerate(costs)]
        assert any(x or y for x, y in coeffs)
        assert sum((abs(x)+abs(y)) << c for (x, y), c in zip(coeffs, costs)) == norm
        for equation in equations:
            values = [times(a, b) for a, b in zip(coeffs, equation)]
            assert all(sum(parts) == 0 for parts in zip(*values))
        return [coeffs[i:i+height+1] for i in range(0, size, height+1)]
    return None


def specialized(coefficients, label):
    """Strip any factor (h-label) by taking the first nonzero Taylor term."""
    for b in range(len(coefficients[0])):
        terms = []
        for row in coefficients:
            x = y = 0
            for j in range(b, len(row)):
                w = comb(j, b)*label**(j-b)
                x += w*row[j][0]
                y += w*row[j][1]
            terms.append((x, y))
        if any(x or y for x, y in terms):
            return terms
    raise ArithmeticError("Zero auxiliary polynomial")


def recover(e, label, bits, slope, coefficients):
    """Factor the real norm polynomial and verify every returned circle point."""
    n = 1+(label << e)
    modulus = 1 << bits
    real, imag = residue(slope, modulus)
    linear = fmpz_poly([-real, 1])
    a, b = fmpz_poly(), fmpz_poly()
    for i, (x, y) in enumerate(reversed(specialized(coefficients, label))):
        a, b = (linear*a+imag*b+(x << (bits*i)),
                linear*b-imag*a+(y << (bits*i)))
    norm = a*a+b*b
    assert norm
    points = set()
    for factor, _ in norm.factor()[1]:
        if factor.degree() != 2 or factor[2] != 1 or factor[0] != n or factor[1] % 2:
            continue
        x = -int(factor[1])//2
        if x*x >= n or x % 4 != 1:
            continue
        y = isqrt(n-x*x)
        if x*x+y*y == n and address(x, y, modulus) == slope:
            points.add((x, y))
    return points


def direct(n):
    points = set()
    for y in range(4, isqrt(n)+1, 4):
        x = isqrt(n-y*y)
        if x*x+y*y == n:
            points.add((x if x % 4 == 1 else -x, y))
    return points


def known_point(e, label):
    n = 1+(label << e)
    assert pow(3, (n-1)//2, n) == n-1 and fmpz(n).is_prime()
    a, b = n, pow(3, (n-1)//4, n)
    while b*b > n:
        a, b = b, a % b
    x, y = b, isqrt(n-b*b)
    if x % 2 == 0:
        x, y = y, x
    assert x*x+y*y == n
    return x if x % 4 == 1 else -x, y


def exhaustive():
    e, label_bits, bits = 29, 3, 15
    labels = range(1, 1 << label_bits)
    found = {h: set() for h in labels}
    start = process_time()
    slopes = range(0, (1 << (bits-2))+1, 2)
    for slope in slopes:
        p = certificate(e, label_bits, bits, slope, 1, 2, 1)
        assert p is not None
        for h in labels:
            found[h].update(recover(e, h, bits, slope, p))
    elapsed = process_time()-start
    start = process_time()
    reference = {h: direct(1+(h << e)) for h in labels}
    assert found == reference
    print("All slopes, counts, lattice and direct CPU seconds", len(slopes),
          [len(found[h]) for h in labels], round(elapsed, 4), round(process_time()-start, 4))


def selected():
    # Deliberately supply known addresses to test reconstruction after the split.
    for e, bits, order in ((93, 39, 1), (143, 50, 2), (245, 85, 2), (391, 136, 1)):
        x, y = known_point(e, 29)
        slope = address(x, y, 1 << bits)
        start = process_time()
        p = certificate(e, 5, bits, slope, order, 2*order, order)
        assert p is not None
        answers = {h: recover(e, h, bits, slope, p) for h in range(1, 32)}
        assert answers[29] == {(x, y)}
        print("Known address e, width, order, nonempty labels, CPU seconds",
              e, bits, order, [h for h in answers if answers[h]], round(process_time()-start, 5))

    # The same prefix can contain points from several labels.
    p = certificate(43, 6, 21, 0, 1, 2, 2)
    assert p is not None
    hits = {h: recover(43, h, 21, 0, p) for h in range(1, 64)}
    assert {h: points for h, points in hits.items() if points} == {
        2*i*i: {(1, i << 22)} for i in range(1, 6)}
    # Exercise removal of a common factor h-2 in an auxiliary polynomial.
    multiple = []
    for row in p:
        extended = [(0, 0)]+row+[(0, 0)]
        multiple.append([(a-2*c, b-2*d) for (a, b), (c, d) in zip(extended, extended[1:])])
    assert recover(43, 2, 21, 0, multiple) == hits[2]


def bound(bits, order, height):
    """Strict upward rounding of the determinant and LLL bit bound."""
    e = EXPONENT
    degree = 2*order
    size = (degree+1)*(height+1)
    equations = order*(order+1)//2
    radius_bits = (e+29)//2-bits+1
    penalty = (e*order+1)//2
    column = penalty+bits*degree+e*height+degree+height+(2*size).bit_length()+1
    mean = radius_bits*order+14*height
    loss = (2*size+2)//4+size.bit_length()
    upper = mean+loss+(equations*column+size-1)//size
    margin = e*order//2-upper
    assert margin > 0 and 6*radius_bits > e
    print("Prefix bits, rank, certified margin bits", bits, 2*size, margin)


if __name__ == "__main__":
    ctx.threads = 1
    start_time = process_time()
    exhaustive()
    selected()
    bound(86_000_000, 20, 2048)
    bound(83_520_000, 256, 131_072)
    print("Total CPU seconds", round(process_time()-start_time, 4))
