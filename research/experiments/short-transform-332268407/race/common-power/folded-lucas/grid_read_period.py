"""Finite integer powers and linear complexity of the cubic Cartier controls."""

from flint import arb, ctx, nmod_poly

from grid_read_cube import cubic_series
from grid_run_locator import BLOCK, OFFSETS
from proth_eta import EXPONENT
from proth_eta_window import rational_degree


def controls():
    lengths = []
    for depth in range(1, 10):
        r = 3**depth
        half = r//3
        precision = 4*half+2
        word = pow(-r, -1, 1 << precision)
        residue = 1
        for i in range(2*half):
            bit = residue % 2
            assert bit == (word >> i) & 1
            residue = (residue+bit*r)//2
            if i+1 < 2*half:
                assert residue != 1
        assert residue == 1
        mask = (1 << (2*half))-1
        assert ((word ^ (word >> half)) & mask) == mask
        if depth > 1:
            period = 2*half//3
            lower = pow(-(r//3), -1, 1 << precision)
            lifted = word ^ (word >> period) ^ (word >> (2*period))
            assert ((lifted ^ lower) & mask) == mask

        # rational_degree starts with bit one. The positive word skips bit zero.
        positive = pow(r, -1, 1 << precision)
        length = rational_degree(word << 1, 2*half+2)[0]
        tail = rational_degree(positive, 2*half+2)[0]
        assert length == tail == half+1
        lengths.append(length)
    print("Control complexities at depths 1 through 9", lengths)


def next_axis(x, size):
    """Newton solve y+y²+y³=x³, independently of fractional powering."""
    cube = x.pow_trunc(3, size)
    y = nmod_poly([], 2)
    precision = 1
    while precision < size:
        precision = min(2*precision, size)
        square = y.pow_trunc(2, precision)
        inverse = (1+square).inverse_series_trunc(precision)
        y = (cube+square).mul_low(inverse, precision)
    assert (y+y**2+y**3).truncate(size) == cube
    return y


def unit_power(f, numerator, denominator, size):
    modulus = 1 << size.bit_length()
    power = numerator*pow(denominator, -1, modulus) % modulus
    return f.pow_trunc(power, size)


def integer_powers():
    size = 2200
    bound = size-1
    block = 32
    short = bound//block+1
    x = nmod_poly([0, 1], 2)
    whole = truncated = correction = nmod_poly([1], 2)
    for depth in range(1, 7):
        r = 3**depth
        x = next_axis(x, size+3**6)
        f = (1+x+x**2).truncate(size)
        precision = (bound//r).bit_length()
        local_power = pow(r, -1, 1 << precision)
        whole = whole.mul_low(f.pow_trunc(local_power, size), size)
        partial = pow(r, -1, block)
        truncated = truncated.mul_low(f.pow_trunc(partial, size), size)
        if r < short:
            carry = (r*partial-1)//block
            term = unit_power(f.truncate(short), -carry, r, short)
            correction = correction.mul_low(term, short)
        lifted = nmod_poly([], 2)
        for i, coefficient in enumerate(correction):
            lifted[i*block] = coefficient

        exact = cubic_series(depth, size+r)
        assert whole == exact == truncated.mul_low(lifted, size)
        terminal = x.right_shift(r).truncate(size)
        bits = (bound//3).bit_length()
        a = pow(-r, -1, 1 << bits)
        assert terminal.pow_trunc(a, size) == exact
        changed = terminal.pow_trunc(a ^ (1 << (bits-1)), size)
        first = 3 << (bits-1)
        assert (changed+exact).truncate(first).is_zero()
        assert changed[first] != exact[first]
    print("Coefficients per representation, first difference after flipping last bit",
          6*size, first)


def actual():
    k = 3*BLOCK-1-3*OFFSETS[0]
    assert k == 191_897 and 3*2**15 < k-1 < k < 3*2**16
    assert 3**11 < k < 3**12
    lower = (EXPONENT*arb(2).log()+arb(k-1).log())/arb(3).log()
    upper = (EXPONENT*arb(2).log()+arb(k).log())/arb(3).log()
    assert 209_590_336 < lower < upper < 209_590_337
    length = 3**17+1
    assert 2*length < EXPONENT < 2*(3**18+1)
    print("First read, terminal bits, full-prefix depth, depth-18 complexity",
          k, EXPONENT+16, 209_590_336, length)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Verification requires assertions")
    ctx.threads = 1
    ctx.prec = 96
    controls()
    integer_powers()
    actual()
