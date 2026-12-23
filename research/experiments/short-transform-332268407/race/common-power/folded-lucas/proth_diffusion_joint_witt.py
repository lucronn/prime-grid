"""Finite checks of the joint residue field and its one-variable projection."""

from collections import defaultdict
from time import process_time

from flint import ctx, nmod_poly

from proth_diffusion_cartier import monomials, multiply
from proth_diffusion_ghost import binary_ah, factor, units
from proth_eta import EXPONENT


def product(size, moment=0, sign=1):
    """Pack z^r Y^s at bit size*s+r. Every term has r <= s."""
    _, limit = units(size.bit_length())
    ah = list(monomials(binary_ah(size)))
    result = 1
    for v in range(1, size):
        multiplier = v if moment else 1
        dyadic = multiplier & -multiplier
        scale = dyadic * 8 ** (v.bit_count() - 1)
        if scale * v >= size:
            continue
        precision = (size - 1) // (scale * v) + 1
        weight = sign * (multiplier // dyadic) * limit(1) * limit(v)
        atom = factor(1, precision, lambda _: weight, ah)
        packed = sum(1 << ((size * v + 1) * scale * i) for i in monomials(atom))
        result = multiply(result, packed, size**2)
    return result


def aggregate_product(size, moment):
    """Recover Witt coordinates from lifted ghost polynomials and rebuild D."""
    depth = (size - 1).bit_length()
    _, limit = units(depth)
    ah = binary_ah(size)
    coordinates = []
    result = 1
    for i in range(depth):
        step = 1 << i
        modulus = 2 * step
        ghost = [0] * size
        for v in range(1, 1 + (size - 1) // step):
            weight = -limit(1) * limit(v) * 8 ** (v.bit_count() - 1)
            ghost[step * v] = weight * (v if moment else 1) % modulus
        remainder = nmod_poly(ghost, modulus)
        for j, earlier in enumerate(coordinates):
            lifted = nmod_poly(earlier, modulus)
            remainder -= (1 << j) * lifted.pow_trunc(1 << (i - j), size)
        values = [int(c) for c in remainder.coeffs()]
        assert all(c % step == 0 for c in values)
        coordinates.append([c // step for c in values])
        # Substitute z^(2^i) A_i(Y) into the binary exponential.
        argument = sum(1 << (size * s + step)
                       for s, c in enumerate(coordinates[-1]) if c)
        assert all(s >= step for s, c in enumerate(coordinates[-1]) if c)
        atom = power = 1
        for n in range(1, 1 + (size - 1) // step):
            power = multiply(power, argument, size**2)
            if (ah >> n) & 1:
                atom ^= power
        result = multiply(result, atom, size**2)
    return result


def tag(series, size, q, label):
    """Place coefficients in the (1+u)^a (1+w)^b basis."""
    terms = defaultdict(int)
    for n in monomials(series):
        s, r = divmod(n, size)
        assert r <= s
        i, j = label(r, s)
        terms[i % q, j % q] |= 1 << n
    return terms


def convolution(left, right, size, q):
    result = defaultdict(int)
    for (a, b), first in left.items():
        for (c, d), second in right.items():
            result[(a + c) % q, (b + d) % q] ^= multiply(first, second, size**2)
    return result


def square_weight(n):
    return sum(1 << (2 * i) for i in monomials(n))


def check_correction():
    size = 40
    raw = product(size)
    inverse = product(size, sign=-1)
    moment = product(size, moment=1)
    moment_inverse = product(size, moment=1, sign=-1)
    assert multiply(raw, inverse, size**2) == 1
    assert multiply(moment, moment_inverse, size**2) == 1
    _, limit = units(size.bit_length())
    ah = list(monomials(binary_ah(size)))
    first_inverse = factor(1, size, lambda _: -limit(1)**2, ah)
    remove_first = sum(1 << ((size + 1) * i) for i in monomials(first_inverse))
    tail = multiply(raw, remove_first, size**2)
    for q in (2, 4, 8):
        # D(zR,YS) / D(zR,Y) times D_wt(z,Y) / D_wt(zS,Y).
        shifted = tag(raw, size, q, lambda r, s: (r, s))
        first = tag(inverse, size, q, lambda r, s: (r, 0))
        second = tag(moment_inverse, size, q, lambda r, s: (0, r))
        correction = convolution(shifted, first, size, q)
        correction = convolution(correction, second, size, q)
        correction = convolution(correction, {(0, 0): moment}, size, q)
        nonzero = maximum = 0
        for a in range(q):
            for b in range(q):
                # Lucas' theorem extracts u^a w^b from R^i S^j.
                value = 0
                for (i, j), coefficient in correction.items():
                    if i & a == a and j & b == b:
                        value ^= coefficient
                if a == 0:
                    row_mask = ((1 << size) - 1) << (b * size)
                    assert value & row_mask == tail & row_mask
                if a == b:
                    top = square_weight(a)
                    assert [n // size for n in monomials(value)
                            if n % size == top] == [top]
                if value and a + b:
                    nonzero += 1
                    degree = max(n % size for n in monomials(value))
                    assert 2 * degree <= square_weight(a) + square_weight(b)
                    maximum = max(maximum, degree)
        assert nonzero and maximum == (q * q - 1) // 3
        print("Period, nonconstant correction entries, largest observed z degree",
              q, nonzero, maximum)


def check_sections():
    size = 128
    raw = product(size)
    inverse = product(size, sign=-1)
    assert multiply(raw, inverse, size**2) == 1
    assert aggregate_product(size, 0) == raw
    assert aggregate_product(size, 1) == product(size, moment=1)
    print("Witt reconstructions and Y precision", 2, size)
    for q in (2, 4, 8, 16):
        parts = tag(raw, size, q, lambda r, s: (r, s))
        assert len(parts) == q * q
        total = 0
        for value in parts.values():
            normalized = multiply(value, inverse, size**2)
            assert normalized
            total ^= normalized
        assert total == 1
        print("Period and nonzero disjoint numerators", q, len(parts))

    mask = (1 << size) - 1
    rows = [(raw >> (s * size)) & mask for s in range(size)]
    columns = tag(raw, size, size, lambda r, s: (r, 0))
    for s in range(size):
        selected = sum(rows[j] << (j * size) for j in range(s, size) if j & s == s)
        normalized = multiply(selected, inverse, size**2)
        assert (normalized >> (s * size)) & mask == rows[s]
        selected = sum(columns[j, 0] for j in range(s, size) if j & s == s)
        normalized = multiply(selected, inverse, size**2)
        column_mask = sum(1 << (size * j + s) for j in range(size))
        assert normalized & column_mask == columns[s, 0]
        if s:
            period = 1 << s.bit_length()
            assert period // 2 & s
    tested = ones = 0
    for q in (4, 8):
        for u in (5, 21, 29):
            for ell in range(1, u // 2 + 1):
                r = ell * q - 3
                s = u * q // 2 - ell
                assert r < size and s < size
                # Direct Y residue at the extended period 16q.
                selected = sum(rows[j] << (j * size) for j in range(s, size, 16 * q))
                section = multiply(selected, inverse, size**2)
                bit = (section >> (s * size + r)) & 1
                assert bit == (rows[s] >> r) & 1
                tested += 1
                ones += bit
    print("Hasse rows and columns each, requested positions, set bits",
          size, tested, ones)


def target():
    depth = (EXPONENT - 4) // 2
    assert depth == 166_096_401 and 2 * depth - 1 == EXPONENT - 6
    # At Q >= 32 the small subtraction of ell cannot change these bit lengths.
    q = 32
    residues = set()
    counts = defaultdict(int)
    for u in (5, 21, 29):
        for ell in range(1, u // 2 + 1):
            r = ell * q - 3
            s = u * q // 2 - ell
            residues.add((r % q, s % q))
            assert 0 <= r <= s < 16 * q
            counts[s.bit_length() - 5] += 1
    assert counts == {2: 2, 4: 24}
    assert len(residues) == 14
    for r, s in residues:
        assert ((r + q // 2) % q, s) not in residues
        assert (r, (s + q // 2) % q) not in residues
        assert ((r + q // 2) % q, (s + q // 2) % q) not in residues
    print("Target degree exponents, joint and Y-only",
          2 * depth, depth + 2, depth + 4)


if __name__ == "__main__":
    ctx.threads = 1
    started = process_time()
    check_correction()
    check_sections()
    target()
    print("CPU seconds", round(process_time() - started, 4))
