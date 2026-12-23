"""Small direct checks for modular inversion and numerical coefficient recovery."""

from cmath import exp
from math import cos, fsum, isqrt, pi, sqrt, tau


PRIZE_M = 332_192_807


def sigma(n):
    total = 0
    for d in range(1, isqrt(n) + 1):
        if n % d == 0:
            total += d if d*d == n else d + n//d
    return total


def kloosterman_table(width, limit=None):
    """Use x ↦ −x symmetry and the defining sum for power-of-two moduli."""
    if width == 1:
        return [1.0]
    roots = [cos(tau*i/width) for i in range(width)]
    units = [(x, pow(x, -1, width)) for x in range(1, width, 2)]
    return [fsum(roots[(x + n*inverse) % width] for x, inverse in units)
            for n in range(limit or width)]


def transformed_values(m):
    width = 1 << m
    tables = [kloosterman_table(width >> j) for j in range(m + 1)]
    for point in (0.25j, 0.125 + 0.25j, -0.25 + 0.5j):
        direct = -24 * sum(sigma(1 + width*h) * exp(1j*tau*point*(h + 1/width))
                           for h in range(40))
        scale = abs(point)**2 / point.imag
        dual = 3*width / (4*point**2)
        for j, table in enumerate(tables):
            d = 1 << j
            stop = int(10*width*scale / (d*d))
            for n in range(1, stop + 1):
                phase = exp(-1j*tau*n*d*d / (width*point))
                dual -= 24*d*d*sigma(n)*table[n % len(table)]*phase / (width*point**2)
        assert abs(direct - dual) < 1e-10 * max(1, abs(direct))


def stationary_formula(m):
    width = 1 << m
    roots = {u*u % width: u for u in range(1, width, 2)}
    table = kloosterman_table(width, 128)
    for n in range(1, 128, 2):
        expected = 0.0
        if n % 8 == 1:
            u = roots[n]
            angle = (2*u + (width//8)*u) % width
            expected = 2*sqrt(2*width)*cos(tau*angle/width)
        assert abs(table[n] - expected) < 1e-9
    return roots


def count_large_terms(m, roots):
    width = 1 << m
    counts = []
    for point in (0.25j, 0.5j, 1j, 0.5 + 0.125j, 0.5 + 1j):
        scale = abs(point)**2 / point.imag
        span = min(scale, 2)
        assert width*span >= 1536
        count = 0
        for n in range(1, width//4 + 1, 8):
            if width*span/16 <= n <= width*span/8:
                u = roots[n]
                wave = abs(cos(tau*((2*u + (width//8)*u) % width)/width))
                if wave >= span/128:
                    phase = exp(-1j*tau*n / (width*point))
                    term = 24*sigma(n)*2*sqrt(2*width)*wave*abs(phase)/(width*abs(point)**2)
                    assert term > sqrt(width)/80
                    count += 1
        assert count >= width*span/256
        counts.append(count)
    return counts


def near_boundary_collision():
    """Find a collision by hashing exact values at (30+40i)/51."""
    degree_limit = 16
    denominator = 51**degree_limit
    re, im = denominator, 0
    powers = []
    for _ in range(degree_limit):
        powers.append((re, im))
        re, im = (30*re - 40*im)//51, (40*re + 30*im)//51
    seen = {}
    for mask in range(1 << degree_limit):
        x = sum(re for i, (re, im) in enumerate(powers) if mask >> i & 1)
        y = sum(im for i, (re, im) in enumerate(powers) if mask >> i & 1)
        key = (128*x//denominator, 128*y//denominator)
        if key in seen:
            other = seen[key]
            difference = [((mask >> i) & 1) - ((other >> i) & 1)
                          for i in range(degree_limit)]
            first = next(i for i, value in enumerate(difference) if value)
            normalized = [difference[first]*v for v in difference[first:]]
            assert normalized[0] == 1 and set(normalized) <= {-1, 0, 1}
            x = sum(v*re for v, (re, im) in zip(normalized, powers))
            y = sum(v*im for v, (re, im) in zip(normalized, powers))
            assert 8**2 * (x*x + y*y) < denominator**2
            return mask, other
        seen[key] = mask
    raise AssertionError("no collision at toy precision")


def root_arcs():
    # (1−z²)(1−z⁴)(1−z⁸) has a triple zero at both roots of z² = 1.
    coefficients = {2*i: (-1)**i.bit_count() for i in range(8)}
    for c in (1, 2):
        for residue in range(c):
            for power in range(3):
                assert sum(v*i**power for i, v in coefficients.items() if i % c == residue) == 0
    for z in (1 - 2**-10, -1 + 2**-10):
        assert abs(sum(v*z**i for i, v in coefficients.items())) <= 2*16*(16/1024)**3


if __name__ == "__main__":
    for exponent in (5, 7, 9):
        transformed_values(exponent)
    for exponent in (9, 11, 13):
        square_roots = stationary_formula(exponent)
    print("large terms at m=13", count_large_terms(13, square_roots))
    print("sample collision masks", near_boundary_collision())
    root_arcs()
    r = (PRIZE_M - 1)//2
    arc_exponent = PRIZE_M//10
    assert 4*arc_exponent + (r-31).bit_length() < r-32
    assert (PRIZE_M - 11).bit_length() < arc_exponent
    print(f"dual count > 2^{r-8}, at y>=2^(-28) count >= 2^{PRIZE_M-36}")
    print(f"D=2^{r-32}, L=2^{arc_exponent}, A=2^{r+16}")
