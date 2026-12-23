"""Small, exact checks of the seed-one modular orbit in characteristic 29."""

from math import comb, gcd, isqrt


PRIME = 29
PRIZE_M = 332_192_807


def ordinary(n):
    """Sum (-1/d) over all divisors with Jacobi symbol (3/d) = 1."""
    total = 0
    for divisor in range(1, isqrt(n) + 1):
        if n % divisor == 0:
            for d in {divisor, n // divisor}:
                if d % 12 in (1, 11):
                    total += 1 if d % 4 == 1 else -1
    return total


def theta_checks():
    limit = 1 + 512 * (2 + 3 * 31)
    counts = [0] * (limit + 1)
    radius = isqrt(limit)
    for x in range(-radius, radius + 1):
        bound = isqrt(limit - x*x)
        for y in range(-bound, bound + 1):
            counts[x*x + y*y] += 1
    for width in (128, 512):
        for index in range(32):
            n = 1 + width * (2 + 3 * index)
            assert n % 24 == 17
            assert counts[n] == 8 * ordinary(n)

    # Exhibit a nonzero Fourier coefficient in each needed residue class.
    for residue in range(1, 512, 8):
        for n in range(residue, limit + 1, 512):
            if n % 3 == 2 and all(n % d for d in range(2, isqrt(n) + 1)):
                assert counts[n] == 8
                break
        else:
            raise AssertionError(residue)


def character_exponent(d, width):
    assert d % 2
    return 0 if d % 4 == 1 else width // 2


def translate(d, slope, shift, width):
    """Reindex by the actual slash action, with shift = b/3 and slope = 3c."""
    a = (1 + shift * slope) * pow(d, -1, width) % width
    output = [None] * width
    for j in range(width):
        image = (shift + d*j) * pow(a + slope*j, -1, width) % width
        assert output[image] is None
        twist = character_exponent(d - slope*image, width)
        output[image] = (twist - j) % width
    return output


def fourier(phases):
    """Exact transform in F_29[z]/(z^16 - 12), with z of order 64."""
    assert len(phases) == 64
    roots = [pow(12, i, PRIME) for i in range(4)]
    assert roots[2] == PRIME - 1
    values = []
    for residue in range(64):
        coefficients = [0] * 16
        for j, phase in enumerate(phases):
            power = (phase + residue*j) % 64
            coefficients[power % 16] += roots[power // 16]
        value = bytes(x % PRIME for x in coefficients)
        if residue % 8 == 1:
            values.append(value)
        else:
            assert not any(value)
    return tuple(values)


def orbit(m):
    width = 1 << m
    representatives = {pow(d, -2, width): d for d in range(1, width, 2)}
    assert len(representatives) == width // 8
    target = bytes(-j % width for j in range(width))
    vectors = set()
    stabilizers = set()
    for square, d in representatives.items():
        for c in range(0, width, 2):
            phases = bytes((width*c*j//4 - square*j*pow(1-c*j, -1, width)) % width
                           for j in range(width))
            vectors.add(phases)
            if phases == target:
                stabilizers.add((square, c))
            for shift in (0, 1, width // 4, width - 1):
                transformed = translate(d, c*d, shift, width)
                scalar = character_exponent(d, width) + shift*pow(d, -1, width)
                assert transformed == [(phase + scalar) % width for phase in phases]

    assert stabilizers == {(1, 0), (1 + width // 2, width // 2)}
    assert len(vectors) == width**2 // 32
    if width == 64:
        assert len({fourier(vector) for vector in vectors}) == len(vectors)

    for square, c in stabilizers:
        for d in range(1, width, 2):
            if pow(d, -2, width) != square:
                continue
            for shift in range(width):
                transformed = translate(d, c*d, shift, width)
                scalar = transformed[0]
                assert all((phase + j - scalar) % width == 0
                           for j, phase in enumerate(transformed))
                assert (28 * scalar % width == 0) == (shift % (width // 4) == 0)
    for valuation in range(2, m):
        conjugate = 2*valuation + max(0, m + 1 - 2*valuation)
        assert m + 1 <= conjugate <= 2*m - 2
    for a in range(1, width, 2):
        assert (a + pow(a, -1, width)) % 4 == 2
    print(f"m={m} projective={len(vectors)} H^28={len(vectors)*width//2} "
          f"scaled^28={len(vectors)*width//4}")


def hasse_checks():
    polynomial = [comb(14, i)**2 % PRIME for i in range(15)]
    assert polynomial[0] and sum(polynomial) % PRIME
    for i in range(14):
        assert ((i+1)**2 * polynomial[i+1] - (14-i)**2 * polynomial[i]) % PRIME == 0
    derivative = [i*polynomial[i] % PRIME for i in range(1, 15)]
    while derivative:
        while len(polynomial) >= len(derivative):
            scale = polynomial[-1] * pow(derivative[-1], -1, PRIME)
            for i, coefficient in enumerate(reversed(derivative), 1):
                polynomial[-i] = (polynomial[-i] - scale*coefficient) % PRIME
            while polynomial and not polynomial[-1]:
                polynomial.pop()
        polynomial, derivative = derivative, polynomial
    assert len(polynomial) == 1
    for m in (7, 9, 11):
        width = 1 << m
        assert gcd(21*width, 7*(1 + 2*width)) == 7
        assert gcd(7, 3*width//4) == 1


if __name__ == "__main__":
    theta_checks()
    hasse_checks()
    for exponent in (6, 7, 8):
        orbit(exponent)
    assert pow(2, PRIZE_M, 3) == 2
    print(f"m={PRIZE_M} H^28=2^{3*PRIZE_M-6} scaled^28=2^{3*PRIZE_M-7} "
          f"G over K_*(q)=21*2^{3*PRIZE_M-5}")
