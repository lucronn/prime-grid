"""Finite checks for the theta contact bound and a sparse half-window filter."""

from fractions import Fraction
from math import gcd, isqrt
from time import process_time

from flint import ctx, nmod_poly

from proth_diffusion_normalized import section_bits
from proth_eta_field import LIMIT, theta
from proth_eta_window import COUNT, EXPONENT, MODULI, insert_row


PRECISION = 1 << 16
HALF_SPLIT = 166_096_400


def series(j, residue=1):
    coefficients = [0]*(PRECISION+1)
    for n in theta(j, residue):
        if n <= PRECISION:
            coefficients[n] = 1
    return nmod_poly(coefficients, 2)


def quotient(a, b, precision):
    return (a*b.inverse_series_trunc(precision)).truncate(precision)


def power(a, exponent, precision):
    result = nmod_poly([1], 2)
    while exponent:
        if exponent % 2:
            result = (result*a).truncate(precision)
        exponent //= 2
        a = (a*a).truncate(precision)
    return result


def tower():
    assert LIMIT > PRECISION
    t = previous = series(2)
    a = nmod_poly([1], 2)
    degree = 0
    for j in range(3, 9):
        r = 1 << j
        s = r//8
        current = series(j)
        other = series(j, 1+r//2)
        assert current+other == previous
        assert min(theta(j, 1+r//2))-1 == r*(2*s-1)
        ratio = quotient(current.right_shift(1), previous.right_shift(1), PRECISION)
        cut = PRECISION//r
        x = nmod_poly([int(ratio[r*i]) for i in range(cut)], 2)
        assert power(x, r, PRECISION) == ratio
        h = quotient(power(t, 2*s-1, cut), (a*a).truncate(cut), cut)
        assert (x*x+x).truncate(cut) == h
        euler = x.derivative().left_shift(1)
        assert euler == h and quotient(euler, x, cut) == x+1
        # Z=T_{j-1} has exact contact M=r(2s-1) and final obstruction h.
        assert next(i for i, c in enumerate(h.coeffs()) if c) == 2*s-1
        assert degree == (s*s-1)//3
        jump = s*s-degree
        assert jump == (2*s*s+1)//3 and 2*jump > s*s
        degree = 2*degree+jump
        genus = (degree+1-2*s)//2
        assert genus == (2*s-1)*(2*s-2)//6
        print("Level, precision, contact M, jump, genus", j, cut, r*(2*s-1), jump, genus)
        previous = current
        a = (a*x).truncate(cut)


def boundaries():
    # A first error exactly at the cutoff may survive a logarithmic derivative.
    cases = 0
    for r in (1, 2, 4, 8, 16, 32, 64):
        for m in range(1, 3*r+2):
            k = (m+r-1)//r
            assert r*(k-1) < m <= r*k
            unit = nmod_poly([1]+[0]*(k-1)+[1], 2)
            lifted = power(unit, r, r*k+1)
            assert lifted.truncate(m) == 1 and lifted[r*k] == 1
            derivative = unit.derivative().left_shift(1)
            assert not derivative.truncate(k) and int(derivative[k]) == k % 2
            cases += 1
    print("Contact rounding checks", cases)


def fourier_filter(stride):
    """Verify the 34 terms in F_2[X]/Phi_289, simultaneously at every primitive root."""
    cyclotomic = sum(1 << (17*j) for j in range(17))
    bad = -pow(stride, -1, 289) % 289
    for u in range(289):
        value = 0
        for j in range(17):
            phase = 17*j*(u-bad)
            value ^= 1 << ((phase+u) % 289)
            value ^= 1 << ((phase+bad) % 289)
        if (u-bad) % 17 == 0:
            value ^= (1 << u) ^ (1 << bad)
        while value.bit_length() >= cyclotomic.bit_length():
            value ^= cyclotomic << (value.bit_length()-cyclotomic.bit_length())
        assert value == 0


def half_window():
    tested = 0
    for i in range(4, 9):
        stride = 1 << i
        half = stride//2
        roots = [a for a in range(1, half//2, 2) if (17*a*a-1) % stride == 0]
        assert len(roots) == 1
        y0 = roots[0]
        u0 = (17*y0*y0-1)//stride
        witnesses = []
        for j in (-3, -1, 1, 3):
            y = abs(y0+j*half)
            if gcd(y, 51) == 1:
                u, rem = divmod(17*y*y-1, stride)
                assert not rem and (u-u0) % 2 and stride < u < 53*stride
                witnesses.append(u)
        assert witnesses
        fourier_filter(stride)
        # Independent product of odd and even square series, excluding multiples of 3.
        bits = section_bits(1+53*stride*stride)
        hits = []
        for u in range(53*stride):
            n = 1+stride*u
            if n % 17 or n % 289 == 0 or (u-u0) % 2 == 0:
                continue
            y = isqrt(n//17)
            predicted = 17*y*y == n and y % 3 != 0
            actual = (bits[n//8] >> (n % 8)) & 1
            assert actual == predicted
            if actual:
                hits.append(u)
            tested += 1
        assert stride < hits[0] == min(witnesses)
        print("Section, stride, first surviving exponent", i, stride, hits[0])
    print("Filtered coefficients", tested)


def arithmetic():
    # Rank of all masks on the last 257 labels.
    width = 1+sum(p-1 for p in MODULI)
    pivots = {}
    for p in MODULI:
        for residue in range(p-1):
            row = sum(1 << j for j in range(width) if (COUNT-width+j) % p == residue)
            insert_row(pivots, row)
    assert len(pivots) == 256 and width == 257
    minimum = 2+3*(COUNT-width)
    assert minimum == 201_325_823
    print("Mask rank, smallest guaranteed final multiplier", len(pivots), minimum)
    # Cancel 2^m before all comparisons. The one-unit margin absorbs small shifts.
    two = Fraction(2)
    for h, direct, before in ((29, 166_096_403, 166_096_400),
                              (minimum, 166_096_415, 166_096_411)):
        assert direct < EXPONENT-3 and before+4 < EXPONENT-3
        assert 18*two**(2*direct-EXPONENT) < h
        assert 1944*two**(2*before-EXPONENT) < h-1
        print("Multiplier, exponents for direct and original mask bounds", h, direct, before)
    i = 100_000_000
    assert 3*i-4 < EXPONENT and i > 4
    for h, exponent in ((29, 16_096_403), (minimum, 16_096_414)):
        assert exponent+i+1 < EXPONENT-3
        shift = 2*exponent+3*i-4-EXPONENT
        assert 624*Fraction(9, 8)*two**shift < h-1
        print("Multiplier, section, exponent after sections", h, i, exponent)
    degree = 12*17**3*18
    constant = 204*degree**34
    assert degree == 1_061_208 and constant.bit_length() == 689
    assert EXPONENT-2*HALF_SPLIT == 7 and 53 < 2**7
    exponent = (HALF_SPLIT-constant.bit_length())//35
    assert exponent == 4_745_591
    print("Half section, exponent after sections", HALF_SPLIT, exponent)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    tower()
    boundaries()
    half_window()
    arithmetic()
    print("CPU seconds", round(process_time()-start, 4))
