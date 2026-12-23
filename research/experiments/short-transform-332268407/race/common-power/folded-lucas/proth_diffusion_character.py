"""Logarithm of the inverse-nome derivative and the binary theta tower."""

from functools import cache
from math import comb, isqrt
from time import process_time

from flint import ctx, nmod_poly

from proth_diffusion_ghost import units, valuation, weighted
from proth_eta import EXPONENT
from proth_eta_paths import path_series, substitute


def cost(n):
    return n.bit_length() - 1 + 3 * (n.bit_count() - 1)


def stabilization(d, s):
    if d > 1:
        return 5 * s + 2
    if s < 2:
        return (3, 5)[s]
    return 5 * s + 1


def log_units(bits):
    modulus = 1 << bits

    @cache
    def alpha(n):
        # ell_n divided by its exact power of two.
        order = cost(n)
        base = 4 * (n - 1) - order
        total = 1 << base if base < bits else 0
        for i in range(n % 2, min(n - 1, 2 * bits), 2):
            k = (n - i) // 2
            shift = 1 + 2 * i + cost(k) - order
            if shift >= bits:
                continue
            coefficient = comb(2 * n, i)
            if shift < 0:
                assert coefficient % (1 << -shift) == 0
                coefficient >>= -shift
            else:
                coefficient <<= shift
            if coefficient % modulus:
                total += coefficient * alpha(k)
        return total % modulus

    def limit(d):
        assert d % 2 == 1
        s = 0
        while stabilization(d, s) < bits:
            s += 1
        return alpha(d << s)

    return alpha, limit


def independent_nome(size, bits):
    """Jacobi hypergeometric expression, without using the duplication formula."""
    modulus = 1 << bits
    central_squared = [1]
    odd_part = 1
    for j in range(1, size):
        odd_part *= (2 * j - 1) * pow(j >> valuation(j), -1, modulus)
        odd_part %= modulus
        central_squared.append((odd_part**2 << (2 * j.bit_count())) % modulus)
    hyper = nmod_poly(central_squared, modulus)
    inverse_b = (hyper * hyper * nmod_poly([1, -16], modulus)).truncate(size)
    b = inverse_b.inverse_series_trunc(size)
    derivative = -(inverse_b.derivative() * b).truncate(size - 1)
    return b, derivative.left_shift(1)


def check_logarithm(derivative):
    precision = derivative.modulus().bit_length() - 4
    length = len(derivative)
    alpha, limit = log_units(precision)
    first, _ = units(20)
    gaps = differences = 0
    for n in range(1, length):
        v = cost(n)
        ell = int(derivative[n]) >> 3
        assert valuation(ell) == v
        assert ell == (alpha(n) << v) % (1 << precision)
        s = valuation(n)
        d = n >> s
        accuracy = stabilization(d, s)
        if 2 * n < length and v + 1 + accuracy < precision:
            delta = (int(derivative[2 * n]) >> 3) - 2 * ell
            assert valuation(delta) == v + 1 + accuracy
            differences += 1
        if d < 32 and accuracy < precision:
            assert valuation(alpha(n) - limit(d)) == accuracy
        for r in range(s + 1, n.bit_length()):
            if (n >> r) & 1:
                low = n % (1 << r)
                assert valuation(alpha(n) - first(low) * alpha(n-low)) == r-low.bit_length()+1
                gaps += 1
    print("Jacobi log coefficients, doubling tests, low/high splits",
          length - 1, differences, gaps)


def support(bits):
    """Generate all odd d with cost below bits by appending binary digits."""
    if bits < 1:
        return
    yield 1
    if bits < 5:
        return
    stack = [1]
    while stack:
        n = stack.pop()
        yield 2*n+1
        if cost(n)+5 < bits:
            stack.append(2*n)
        if cost(n)+8 < bits:
            stack.append(2*n+1)


def reduced(bits):
    modulus = 1 << bits
    _, limit = log_units(bits)
    return {d: (limit(d) << cost(d)) * pow(d, -1, modulus) % modulus
            for d in support(bits)}


def trace(values, degree, modulus):
    period = (1 << degree) - 1
    result = [0] * period
    for d, coefficient in enumerate(values):
        for _ in range(degree):
            result[d] += int(coefficient)
            d = 2*d % period
    return [x % modulus for x in result]


def orbit_trace(degree, bits):
    """Compute all orbit sums in the group algebra of the odd-order roots."""
    modulus = 1 << bits
    period = (1 << degree) - 1

    def product(a, b):
        c = a * b
        return c.truncate(period) + c.right_shift(period)

    z = nmod_poly([1] if degree == 1 else [0, 1], modulus)
    for _ in range(bits):
        prev = nmod_poly([int(z[(2*i) % period]) for i in range(period)], modulus)
        lifted = product(prev, 1 + 4*z)
        new = product(lifted, lifted)
        if new == z:
            break
        z = new
    else:
        raise ArithmeticError("The periodic lift did not stabilize")
    z2 = product(z, z)
    result = z
    power = z
    for j in range(1, (bits+3)//4):
        power = product(power, z2)
        result += power * ((pow(2*j+1, -1, modulus) << (4*j)) % modulus)
    return trace(result.coeffs(), degree, modulus)


def check_orbits():
    bits = 22
    modulus = 1 << bits
    coefficients = reduced(bits)
    checks = 0
    for degree in range(1, 12):
        grouped = [0] * ((1 << degree) - 1)
        for d, value in coefficients.items():
            grouped[d % len(grouped)] += value
        assert trace(grouped, degree, modulus) == orbit_trace(degree, bits)
        checks += len(grouped)
    print("Source entries and cyclic trace comparisons", len(coefficients), checks)
    start = process_time()
    full = orbit_trace(11, 56)
    print("56-bit orbit, residues 0, 1, 29, CPU seconds",
          full[0], full[1], full[29], round(process_time() - start, 5))
    assert sum(full) % (1 << 56) == (11 * orbit_trace(1, 56)[0]) % (1 << 56)
    counts = [1, 1, 1, 1]
    while len(counts) < 56:
        counts.append(counts[-1]+counts[-4])
    assert len(coefficients) == counts[bits-1]
    print("Support at 56 bits", counts[-1])
    start = process_time()
    point_count_check(full, 56)
    print("Fourier replay CPU seconds", round(process_time()-start, 5))
    _, limit = log_units(56)
    for d, gap in ((1, 14), (29, 18)):
        gamma = (limit(d) << cost(d)) * pow(d, -1, 1 << 56) % (1 << 56)
        assert valuation(full[d] - gamma) == gap
        print("Index, aggregate, individual coefficient, common low bits",
              d, full[d], gamma, gap)


def normalized_rows(b, size, depth):
    """Hasse coefficients of A(x(1+v))/A(x) from its integral differential."""
    modulus = b.modulus() // 8
    precision = modulus.bit_length() - 1
    order = 1 << depth
    assert precision > (order - 1) - (order - 1).bit_count()
    rows = [nmod_poly([1], modulus)]
    logder = [None]
    for j in range(1, order):
        values = [0] * size
        for n in range(j, size):
            values[n] = (-(int(b[n]) >> 3) * comb(n-1, j-1)) % modulus
        logder.append(nmod_poly(values, modulus))
        total = nmod_poly([], modulus)
        for i in range(1, j+1):
            total += logder[i] * rows[j-i]
        shift = valuation(j)
        inverse = pow(j >> shift, -1, modulus)
        assert all(int(a) % (1 << shift) == 0 for a in total.truncate(size).coeffs())
        rows.append(nmod_poly([int(total[n]) >> shift for n in range(size)], modulus)
                    * inverse)
    return [nmod_poly([int(c) % 2 for c in row.coeffs()], 2) for row in rows]


def check_ratios(b):
    size = 512
    maximum = 6
    rows = normalized_rows(b, size, maximum)
    packed = path_series(size)
    packed_weighted = weighted(packed, size)
    binary_a = nmod_poly([(packed >> i) & 1 for i in range(size)], 2)
    for j, row in enumerate(rows):
        expected = nmod_poly([int(binary_a[i]) if i & j == j else 0 for i in range(size)], 2)
        assert (binary_a * row).truncate(size) == expected
    checked = circles = 0
    for depth in range(1, maximum+1):
        order = 1 << depth
        den = sum(rows[:order])
        num = nmod_poly([], 2)
        power = 2
        while power < size:
            # In S(x(1+v)), the v terms come from powers of two.
            width = order - power if power < order else 0
            num += (den + sum(rows[:width])).left_shift(power)
            power *= 4
        assert den[0] == 1
        ratio = (num * den.inverse_series_trunc(size)).truncate(size)
        projected = nmod_poly([int(binary_a[i]) if not i % order else 0
                               for i in range(size)], 2)
        expected = nmod_poly([((packed_weighted >> i) & 1) if not i % order else 0
                              for i in range(size)], 2)
        assert (den * binary_a).truncate(size) == projected
        assert (ratio * projected).truncate(size) == expected
        assert all(i % order == 0 or not ratio[i] for i in range(size))
        height = size // order
        checked += height
        raw = sum(int(expected[order*i]) << i for i in range(height))
        subst = substitute(raw, height)
        for h in range(2, height, 3):
            number = 1 + (h << (depth+3))
            pairs = 0
            for y in range(4, isqrt(number)+1, 4):
                x2 = number-y*y
                pairs += isqrt(x2)**2 == x2
            assert (subst >> h) & 1 == pairs % 2
            circles += 1
    print("Hasse coefficients, ratio terms and circle tests", len(rows)*size,
          checked, circles)


def point_count_check(full, bits):
    """Recover the degree-eleven orbit coefficients via elliptic curve counts."""
    from proth_diffusion_orbit_trace import unit_root, negative_log_quarter

    degree = 11
    order = (1 << degree) - 1
    binary = (1 << degree) | 5
    powers = []
    y = 1
    for _ in range(order):
        powers.append(y)
        y <<= 1
        if y > order:
            y ^= binary
    assert y == 1 and sorted(powers) == list(range(1, order+1))

    # The sign for x is (-1)^Tr(x). Compute the binary trace on this basis.
    @cache
    def field_trace(i):
        value = 0
        for _ in range(degree):
            value ^= powers[i]
            i = 2*i % order
        assert value in (0, 1)
        return value

    signs = [1 - 2*field_trace(i) for i in range(order)]
    residues = [0] * (order + 1)
    for i in range(order):
        residues[powers[i]] = signs[-i]
    # Additive Fourier transform of the sign at 1/x gives the Kloosterman sums.
    for bit in range(degree):
        stride = 1 << bit
        for first in range(0, order+1, stride*2):
            for i in range(first, first+stride):
                a, b = residues[i], residues[i+stride]
                residues[i], residues[i+stride] = a+b, a-b
    @cache
    def logarithm(a):
        return negative_log_quarter(unit_root(a, order+1, bits), bits)

    logvalues = []
    for i in range(order):
        dual = sum(field_trace((i+j) % order) << j for j in range(degree))
        a = -residues[dual]
        assert a*a <= 4*(order+1)
        value = logarithm(a)
        assert valuation(value) == valuation(order+2-a) - 2
        logvalues.append(value)

    # Frobenius acts by a translation with this valuation on the Witt fibre.
    levels = [valuation(value) for value in logvalues]
    assert all(level <= degree-2 for level in levels)
    counts = [levels.count(i) for i in range(degree-1)]
    print("Point valuations and minimum log2 extension degree", counts,
          EXPONENT - 3 - max(levels))

    modulus = 1 << bits
    poly = nmod_poly([(binary >> j) & 1 for j in range(degree+1)], modulus)
    root = nmod_poly([0, 1], modulus)
    for _ in range((bits+degree-2)//degree):
        for _ in range(degree):
            root = (root*root) % poly
    powers_lifted = []
    y = nmod_poly([1], modulus)
    for _ in range(order):
        powers_lifted.append(int(y[0]))
        y = (y*root) % poly
    assert y == 1
    # For each exponent d use the constant coefficient of the inverse DFT.
    # The result is a scalar, and it is constant along a doubling orbit.
    checked = set()
    for d in range(order):
        if d in checked:
            continue
        total = sum(value * powers_lifted[-d*i % order] for i, value in enumerate(logvalues))
        coefficient = total * pow(order, -1, modulus) % modulus
        for _ in range(degree):
            assert full[d] % modulus == coefficient
            checked.add(d)
            d = 2*d % order
    assert len(checked) == order
    print("Point-count Fourier coefficients and bits", len(checked), bits)


def check_sparse_inputs():
    from proth_diffusion_ratio import sparse_bit

    bits = 48
    _, high_limit = log_units(bits)
    _, low_limit = units(bits)
    for r in (48, 57, 64):
        for y in (1, 3, 29):
            d = 1 + (y << r)
            assert high_limit(d) == low_limit(1) * high_limit(y) % (1 << bits)
    start = process_time()
    _, high_limit = log_units(bits)
    _, low_limit = units(bits)
    unit = low_limit(1) * high_limit(29) % (1 << bits)
    print("Unit at 1 + 29*2^m and CPU seconds", unit, round(process_time()-start, 5))
    assert unit == 262880467768705
    assert cost(29) == 13
    assert EXPONENT >= bits
    for m in (27, 93, 1175, 1191, EXPONENT):
        for u in (5, 21, 29):
            positions = [1] + [m-6+i for i in range(u.bit_length()) if (u >> i) & 1]
            assert sparse_bit(positions) == 0
        if m != EXPONENT:
            n = 1 + (29 << m)
            assert (pow(3, (n-1)//2, n) == n-1) == (m != 1191)
    print("Ratio-only triples at four controls and the target", "000")


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    b, derivative = independent_nome(8192, 63)
    check_logarithm(derivative)
    check_ratios(b)
    check_orbits()
    check_sparse_inputs()
    print("Total CPU seconds", round(process_time()-start, 4))
