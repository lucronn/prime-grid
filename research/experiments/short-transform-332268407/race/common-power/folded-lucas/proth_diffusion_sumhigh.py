"""One theta kernel for all tail polynomials with x below a power of two."""

from functools import cache
from math import isqrt
from time import process_time

from flint import ctx

from proth_diffusion_bands import radix_rows
from proth_diffusion_bandinverse import MASKS
from proth_diffusion_boundary import build, shorter_mask
from proth_diffusion_cartier import monomials, multiply
from proth_diffusion_compose import apply
from proth_diffusion_normalize import SELECTED
from proth_diffusion_scalar import power
from proth_eta_paths import substitute


def theta(period, a, size, padding=0):
    radius = isqrt(size//period)+2
    return sum(1 << (period*i*i+a*i+padding) for i in range(-radius, radius+1)
               if period*i*i+a*i < size)


def lambert_unit(a, size):
    """q^(-a) X(q^16,q^a), via odd multiples of the two residue classes."""
    result = 0
    for start in (a, 32-a):
        for step in range(start, size+a, 32):
            for j in range(step, size+a, 2*step):
                result ^= 1 << (j-a)
    return result


def triangle(a, cutoff, size):
    """Direct normalized triangle sum, stopping each side at the precision."""
    result = 0
    for n in range(cutoff, (size+a*cutoff+a-1)//a, 2*cutoff):
        for side in (1, -1):
            j = n-int(side < 0)
            while j >= int(side < 0):
                shift = 16*(n*n-j*j)+a*side*j-a*cutoff
                if shift >= size:
                    break
                assert shift >= 0
                result ^= 1 << shift
                j -= 1
    return result


def scale(bits, stride):
    return sum(1 << (j*stride) for j in monomials(bits))


def folded(a, cutoff, size):
    """Shifted Lambert expansion and the inverse unit in the same coordinate."""
    assert cutoff >= 4 and size <= 16*cutoff**2-a*cutoff
    kernel = 0
    for k in range(1-cutoff, cutoff):
        step = abs(32*k+a)
        start = cutoff*(step-a)-16*k*k-a*k
        assert start >= 0
        for j in range(start, size, 2*cutoff*step):
            kernel ^= 1 << j
    assert kernel == triangle(a, cutoff, size)
    precision = (size-1)//cutoff+1
    inverse = power(lambert_unit(a, precision), -1, precision)
    return multiply(kernel, scale(inverse, cutoff), size)


def check_series(size=2048):
    checks = 0
    for a in (1, 3, 5, 7, 9, 15):
        unit = lambert_unit(a, size)
        for cutoff in (1, 2, 4, 8, 16):
            right = multiply(triangle(a, cutoff, size), theta(16, a, size), size)
            right = multiply(right, power(unit, -cutoff, size), size)
            bound = (size+a*cutoff)//16+1
            row = radix_rows(bound)
            left = 0
            for x in range(cutoff):
                coefficients = substitute(row(x), bound)
                poly = sum(1 << (16*j-a*x) for j in monomials(coefficients)
                           if 16*j-a*x < size)
                left ^= multiply(poly, power(unit, -x, size), size)
            assert left == right
            checks += size
    print("Individual theta coefficients", checks)


@cache
def restricted(a, cutoff):
    """Compute the restricted raw row by multiplying the theta and Lambert series."""
    height = 1 if a == 5 else 29
    stride = 2*cutoff**2
    size = height*stride+1
    correction = folded(a, cutoff, (size-1)//4+1)
    if a == 1:
        first = {}
        for j in monomials(correction):
            first.setdefault(j % cutoff, j)
        assert len(first) == cutoff
        for k in range(cutoff):
            plus = 32*cutoff*k-16*k*k-k
            minus = 16*cutoff**2-16*k*k-cutoff-k
            assert first[plus % cutoff] == min(plus, minus) <= 12*cutoff**2
    # Theta at a=5 begins at degree -1. Shift up by one until multiplying by S.
    odd = theta(4, a, size, padding=1)
    even = sum(1 << (i*i-1) for i in range(1, isqrt(size)+1))
    raw = multiply(odd, even, size)
    result = multiply(raw, scale(correction, 4), size)
    return [(result >> (stride*h)) & 1 for h in range(height+1)]


def check_masks():
    for cap in (29, 49):
        pairs = SELECTED if cap == 29 else shorter_mask()
        cols, _, goal = build(pairs)
        for cutoff in (4, 8, 16, 32, 64):
            length = 2*cutoff.bit_length()-1
            row = radix_rows(cutoff**2//3)
            count = 0
            for x in range(cutoff):
                for weight in monomials(row(x)):
                    state = 1
                    for j in range(length):
                        symbol = 2*(x >> j & 1)+(weight >> j & 1)
                        state = apply(state, cols[symbol])
                    count += (state & goal).bit_count() % 2
            bit = 1
            for h in MASKS[cap]:
                bit ^= restricted(1 if h > 0 else 3, cutoff)[abs(h)]
            if cap == 49:
                bit ^= restricted(3, cutoff)[1] ^ restricted(5, cutoff)[1]
            assert count % 2 == bit
            print("Mask length, m, directly accepted pairs, kernel parity",
                  len(pairs), length+4, count, bit)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    check_series()
    check_masks()
    print("CPU seconds", round(process_time()-start, 4))
