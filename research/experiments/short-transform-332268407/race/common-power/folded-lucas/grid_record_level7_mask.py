"""Check pointwise limits of auxiliary odd levels on the level-seven trace rows."""
from math import gcd, isqrt
from time import process_time

from flint import ctx, fmpz
import numpy as np

from grid_record_level7 import DEGREE
from grid_record_mixed import EXP, H_EXP, U
from grid_record_normscan import E, R, remaining_labels


def descent_cut(degree):
    """The deepest proper subfield has degree at most degree/minimum prime."""
    assert gcd(degree, 6) == 1
    least = min(int(p) for p, _ in fmpz(degree).factor())
    return (degree//least+3)//2


def ranges(degree, stride, base_bits, precision):
    """Return Hasse interval and target exponents, and the two level cutoffs."""
    # Width before dividing by the optional 2^u+1 is 2^H * sqrt(512)/21.
    assert 512*14**2 > (21*15)**2
    if base_bits:
        assert base_bits >= 5 and gcd(1+pow(2, base_bits, 21), 21) == 1
        assert 15*32 > 14*33
    window = (degree-1)//2 - precision - 2 - base_bits
    period = stride + 2 - precision
    assert window > period >= 1
    all_levels = (window+1)//2
    assert 2*all_levels-2 < window
    separate = (period+1)//2 if period >= 3 else None
    if separate:
        assert 2*separate-2 <= period-1
    return window, period, all_levels, separate


def multiply_sum(poly, terms):
    """Multiply a binary coefficient bitset by 1+X+...+X^(terms-1)."""
    if terms == 1:
        return poly
    half = multiply_sum(poly, terms//2)
    result = half ^ (half << (terms//2))
    if terms % 2:
        result ^= poly << (terms-1)
    return result


def fold(poly, period):
    """Reduce a coefficient bitset modulo X^period + 1."""
    while poly.bit_length() > period:
        blocks = (poly.bit_length()-1)//period
        shift = period << (blocks.bit_length()-1)
        poly = (poly >> shift) ^ (poly & ((1 << shift)-1))
    return poly


def witness(bits):
    limit = 1 << bits
    poly = 0b11
    for m in range(3, limit, 2):
        poly = multiply_sum(poly, m)
    assert poly.bit_length()-1 == 1+(limit//2)*(limit//2-1)
    assert fold(poly, 2) == 0b11
    for m in range(1, limit, 2):
        assert fold(poly, m) == 0
    return poly


def check_descent(degree, precision):
    checked = 0
    for d in range(1, degree):
        if degree % d:
            continue
        q = 1 << d
        bound = isqrt(4*q)
        for x in range(-bound+(bound+1) % 2, bound+1, 2):
            a, z = 2, x
            for _ in range(1, degree//d):
                a, z = z, x*z-q*a
            for sign in (-1, 1):
                level = (z-sign*((1 << degree)+1)) % 7 == 0
                assert level == ((x-sign*(q+1)) % 7 == 0)
                assert not (level and (z-1) % (1 << precision) == 0)
            checked += 1
    return checked


def small(degree, stride, base_bits=0, last_bit=False):
    cut = descent_cut(degree)
    precision = stride+1 if last_bit else cut
    window, period, bits, separate = ranges(degree, stride, base_bits, precision)
    tested = check_descent(degree, cut)
    poly = witness(bits)
    folded = fold(poly, 1 << period)
    assert folded
    # Choose a residue with odd support in the folded polynomial.
    hit = (folded & -folded).bit_length()-1
    if separate:
        short = witness(separate)
        assert short & 1 and short.bit_length()-1 < 1 << (period-1)
    base = (1 << base_bits)+1 if base_bits else 1
    step = (21*base) << precision
    q = 1 << degree
    bound = isqrt(4*q)
    for c in (1, 3):
        lift = c*base - (1 << (3*base_bits-stride+1)) if base_bits else c
        center = 1+(lift << stride)
        assert (center-1) % (1 << cut) == 0
        if base_bits:
            assert center % base == 3
        for row in (q+1, -q-1):
            for mod3 in (1, 2):
                # Choose the origin so target sites are t=0 modulo 2^period.
                origins = (center+((base*v) << (stride+2)) for v in range(21))
                origin, = (z for z in origins if z % 3 == mod3 and (z-row) % 7 == 0)
                low = -((bound+origin)//step)
                high = (bound-origin)//step
                assert high-low+1 >= 1 << window
                start = low+(-hit-low) % (1 << period)
                assert start+poly.bit_length()-1 <= high
                assert sum((poly >> i) & 1 for i in range(hit, poly.bit_length(), 1 << period)) % 2
    print("degree, free odd base, bits, lower traces, odd level ceiling, witness degree",
          degree, base, precision, tested, 1 << bits, poly.bit_length()-1)


def production():
    assert E-2 == 332_192_839 and EXP-2 == DEGREE == 332_192_849
    for degree, stride, base_bits in ((E-2, R, 0), (DEGREE, H_EXP-1, U)):
        cut = descent_cut(degree)
        for precision in (5, cut, stride+1):
            limits = ranges(degree, stride, base_bits, precision)
            assert limits[0]-limits[1] == 22
            print("degree, dyadic bits, window/period/level/individual exponents",
                  degree, precision, limits)
    assert pow(2, R, 7) == 2
    total = 0
    for residue, labels in remaining_labels():
        rows = np.bincount((1+2*labels) % 7, minlength=7)[3:5]
        assert rows.min() > 0
        print("label mod 12, levels 3 and 4", residue, rows.tolist())
        total += int(rows.sum())
    assert total == 5_230_653


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    ctx.threads = 1
    start = process_time()
    small(35, 12)
    small(49, 18)
    small(49, 12, 6)
    small(65, 18, 8)
    small(49, 18, last_bit=True)
    small(65, 18, 8, last_bit=True)
    production()
    print("CPU seconds", round(process_time()-start, 3))
