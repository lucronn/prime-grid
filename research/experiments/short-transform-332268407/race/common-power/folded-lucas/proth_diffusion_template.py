"""Hasse sections and finite Witt coordinates of a common Artin-Hasse product."""

from math import comb
from time import process_time

from flint import ctx, nmod_poly

from proth_diffusion_cartier import monomials, multiply
from proth_diffusion_ghost import binary_ah, units, valuation
from proth_eta import EXPONENT


def exponent(bits):
    _, limit = units(bits)
    return -limit(1)**2 % (1 << bits)


def direct(start, size):
    """Literal binary product of all active template factors."""
    ah = list(monomials(binary_ah(size)))
    power = exponent(size.bit_length())
    result = 1
    for i in range(start, size.bit_length()):
        for bit in monomials(power):
            step = (1 + (1 << i)) << bit
            if step < size:
                atom = sum(1 << (n * step) for n in ah if n * step < size)
                result = multiply(result, atom, size)
    return result


def support(start, size):
    """Powers in the first coordinate of the Witt sum S, grouped by Frobenius."""
    return [[(1 + (1 << i)) << j for i in range(start, size.bit_length())
             if (1 + (1 << i)) << j < size] for j in range(size.bit_length())]


def factor_coordinates(start, depth, size, a=0, b=0):
    """Recover the coefficients of E(c_n u^n) from the logarithmic derivative."""
    lam = exponent(depth)
    groups = support(start, size)
    result = [0]
    for n in range(1, 1 << depth):
        v = valuation(n)
        d = n >> v
        modulus = 2 << v
        sign = -1 if n % 2 == 0 else 1
        # A constant b contributes the limiting binomial coefficient.
        ghost = [0] * size
        ghost[0] = sign * b
        cutoff = 0 if n == 1 else v + (n - 1).bit_length()
        for j, indices in enumerate(groups):
            coefficient = comb((1 << j) - 1, n - 1)
            if j >= cutoff:
                assert (coefficient - sign) % modulus == 0
                coefficient = sign
            for i in indices:
                ghost[i] += coefficient
            if 1 << j < size:
                ghost[1 << j] += a * coefficient
        residue = nmod_poly(ghost, modulus) * (lam * pow(d, -1, modulus))
        for i in range(v):
            earlier = result[d << i]
            lifted = nmod_poly([(earlier >> j) & 1 for j in range(size)], modulus)
            residue -= (1 << i) * lifted.pow_trunc(1 << (v - i), size)
        values = [int(c) for c in residue.coeffs()]
        assert all(t % (1 << v) == 0 for t in values)
        result.append(sum((t >> v) << j for j, t in enumerate(values)))
    return result


def jet(start, depth, size, a=0, b=0):
    """Multiply the binary factors in the jet variable u, keeping the x precision."""
    q = 1 << depth
    coordinates = factor_coordinates(start, depth, size, a, b)
    ah = binary_ah(q)
    result = [1] + [0] * (q - 1)
    for n, c in enumerate(coordinates[1:], 1):
        old = result.copy()
        power = 1
        for j in range(1, (q - 1) // n + 1):
            power = multiply(power, c, size)
            if (ah >> j) & 1:
                for k in range(j * n, q):
                    result[k] ^= multiply(power, old[k - j * n], size)
    return result


def sections(coefficients):
    """Change basis from u^n to (1+u)^r using the subset transform."""
    result = coefficients.copy()
    bit = 1
    while bit < len(result):
        for i in range(len(result)):
            if not i & bit:
                result[i] ^= result[i | bit]
        bit <<= 1
    return result


def check_direct():
    size = 512
    count = 0
    for start in range(2, 7):
        depth = min(start, 5)
        q = 1 << depth
        product = direct(start, size)
        exponents = list(monomials(product))
        h = jet(start, depth, size)
        for n in range(q):
            selected = sum(1 << j for j in exponents if (j & n) == n)
            assert multiply(product, h[n], size) == selected
        for r, value in enumerate(sections(h)):
            selected = sum(1 << j for j in exponents if j % q == r)
            assert multiply(product, value, size) == selected
        count += size * q

        # Independently evaluate the first two symmetric sums of the monomials.
        first = second = 0
        for group in support(start, size):
            for degree in group:
                second ^= first << degree
                first |= 1 << degree
        mask = (1 << size) - 1
        assert h[1] == first
        fourth = sum(1 << (4 * j) for j in monomials(first) if 4 * j < size)
        assert h[2] == (second ^ fourth) & mask
        even = sum(1 << (i // 2) for i in exponents if i % 2 == 0)
        odd = sum(1 << (i // 2) for i in exponents if i % 2)
        shift = sum(1 << (1 << j) for j in range(start - 1, size.bit_length()))
        assert multiply(odd, 1 ^ first, size // 2) == multiply(even, shift, size // 2)
    print("Direct jet coefficients and normalized section coefficients each", count)


def binary_rank(values):
    pivots = {}
    for value in values:
        while value:
            position = value.bit_length()
            if position not in pivots:
                pivots[position] = value
                break
            value ^= pivots[position]
    return len(pivots)


def check_translations():
    size = 128
    for depth in (2, 3):
        q = 1 << depth
        start = depth
        original = jet(start, depth, size)
        base = sections(original)
        values = set()
        for a in range(q):
            for b in range(q):
                translated = jet(start, depth, size, a, b)
                y = sections(translated)
                values.add(y[0])
                if a == 0:
                    shift = exponent(depth) * b % q
                    assert y == [base[(r - shift) % q] for r in range(q)]
                if a or b:
                    first = (a | b) & -(a | b)
                    assert translated[:first] == original[:first]
                    assert translated[first] != original[first]
        assert len(values) == q * q
        rank = binary_rank(values)
        difference_rank = binary_rank(v ^ base[0] for v in values)
        assert rank == q * (q + 1) // 2 and difference_rank == rank - 1
        print("Depth, normalized zero-section values, orbit and difference ranks",
              depth, len(values), rank, difference_rank)


if __name__ == "__main__":
    ctx.threads = 1
    start_time = process_time()
    check_direct()
    check_translations()
    first = 166_096_401
    assert EXPONENT - 6 + 4 - first + 1 == 166_096_405
    print("Target depth and degree exponent", first, 2 * first)
    print("CPU seconds", round(process_time() - start_time, 4))
