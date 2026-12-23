"""Characteristic-two coefficient, extension-rank and rational-parameter controls."""

from math import isqrt

from flint import fq_default_ctx


def minimal(field, value):
    """Descending coefficients of the minimal polynomial over F4."""
    conjugates = []
    root = value
    while root not in conjugates:
        conjugates.append(root)
        root = root**4
    assert root == value
    coeffs = [field.one()]
    for root in conjugates:
        updated = coeffs+[field.zero()]
        for i, c in enumerate(coeffs):
            updated[i+1] += c*root
        coeffs = updated
    assert all(c**4 == c for c in coeffs)
    return coeffs


def rank(rows):
    size = len(rows)
    for k in range(size):
        pivot = next(i for i in range(k, size) if not rows[i][k].is_zero())
        rows[pivot], rows[k] = rows[k], rows[pivot]
        for i in range(k+1, size):
            multiplier = rows[i][k]/rows[k][k]
            for j in range(k, size):
                rows[i][j] -= multiplier*rows[k][j]
    return size


def identities(field, value):
    p = minimal(field, value)
    r = len(p)-1
    nmax = 3*r+7
    coeff = [field.zero()]+[value**i for i in range(1, nmax+1)]
    for n in range(1, nmax+1):
        corrected = coeff[n]
        if n > r:
            corrected += value**r*coeff[n-r]**(4**r)
        assert corrected == (coeff[n] if n <= r else field.zero())
        mapped = sum((coeff[n-i]*p[i]**(4**(n-i)) for i in range(min(n, r+1))),
                     field.zero())
        if n > r:
            assert mapped.is_zero()
    rows = [[coeff[n-i]**(4**i) for i in range(r)] for n in range(r, 2*r)]
    assert rank(rows) == r

    # A full block of r coefficients, followed by two exact block doublings.
    block = [field.zero()]+[value**i for i in range(1, r+1)]
    for _ in range(2):
        length = len(block)-1
        block += [value**length*c**(4**length) for c in block[1:]]
    assert all(c == value**i for i, c in enumerate(block) if i)
    return r


def coefficients(field, value, products, cumulative, literal):
    zero = field.zero()
    for j_limit in (3, 8):
        for x, powers in literal.items():
            h = (x & -x).bit_length()-1
            n = x*x+1
            actual = zero
            tail = zero
            for j, poly in enumerate(products, start=1):
                if (poly >> n) & 1:
                    actual += value**min(j, j_limit+1)
                    tail += value**(j_limit+1)
                    if j <= j_limit:
                        tail += value**j+value**(j_limit+1)
            actual += value**min(h, j_limit+1)
            wanted = sum((value**min(j, j_limit+1) for j in powers), zero)
            assert actual == wanted == tail+value**min(h, j_limit+1)
            unary = value**min(h, j_limit+1)
            for j in range(1, j_limit+2):
                if cumulative[j-1] >> n & 1:
                    unary += value**j if j == 1 else value**j+value**(j-1)
            assert unary == actual


def main():
    xmax = 256
    limit = xmax*xmax+1
    odd = [s*s for s in range(1, isqrt(limit)+1, 2)]
    delta = sum(1 << index for index in odd)
    square = sum(1 << (s*s) for s in range(1, xmax+1))
    products = []
    cumulative = []
    for j in range(1, 10):
        product = 0
        all_points = 0
        for t in range(1, (xmax >> j)+1):
            all_points ^= square << ((t << j)**2)
        cumulative.append(all_points)
        for exponent in odd:
            shift = exponent << (2*j)
            if shift >= limit:
                break
            product ^= delta << shift
        products.append(product)
    literal = {}
    for x in range(2, xmax+1, 2):
        points = []
        for a in range(2, x, 2):
            b2 = x*x+1-a*a
            if isqrt(b2)**2 == b2:
                points.append((a & -a).bit_length()-1)
        literal[x] = points
    cases = 0
    for degree in (4, 6, 8, 64):
        field = fq_default_ctx(2, degree, "z")
        z = field.gen()
        values = [z, field.one()]
        if degree == 4:
            values = [sum((z**i for i in range(4) if bits >> i & 1), field.zero())
                      for bits in range(1, 16)]
        ranks = []
        for value in values:
            ranks.append(identities(field, value))
            coefficients(field, value, products, cumulative, literal)
            cases += 2*len(literal)
        assert max(ranks) == degree//2 and min(ranks) == 1
        print("Binary field degree and relative ranks", degree, ranks)
    print("Full and clipped coefficient comparisons", cases)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable series checks")
    main()
