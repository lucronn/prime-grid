"""A divisor-pair transform and a collapsed diagonal for the truncated theta row."""

from math import isqrt
from time import process_time

from flint import ctx

from proth_diffusion_bands import radix_rows
from proth_diffusion_boundary import build
from proth_diffusion_cartier import monomials, multiply
from proth_diffusion_compose import apply
from proth_diffusion_minproject import MASKS, QUADRATIC, labels
from proth_diffusion_scalar import power
from proth_diffusion_sumhigh import folded, scale, theta


def odd_offsets(a, modulus, bound):
    for first in (a, modulus-a):
        yield from range(first, bound, modulus)


def geometric(step, size):
    return sum(1 << j for j in range(0, size, step))


def lambert(a, size):
    result = 0
    for width in odd_offsets(a, 32, 2*size+a):
        first = (width-a)//2
        result ^= geometric(width, size-first) << first
    return result


def divisor_series(a, size):
    result = 0
    for d in odd_offsets(a, 16, size):
        result ^= geometric(d, size) ^ 1
    return result


def check_derivative(size):
    odd = sum(1 << j for j in range(1, size, 2))
    for a in range(1, 16, 2):
        unit = lambert(a, size)
        derivative = multiply(odd & unit, power(unit, -1, size), size)
        assert derivative == divisor_series(a, size)
    print("Log derivative coefficients checked", 8*size)


def first_cost(divisor, inverse, width, modulus):
    """First c with divisor | width²+modulus*c and its partner strictly larger."""
    residue = (-width*width*inverse) % divisor
    difference = divisor*divisor-width*width-modulus*residue
    return residue+divisor*(1+difference//(modulus*divisor))


def divisor_row(a, cutoff, height):
    """All odd factor pairs with their two free nonnegative parameters summed."""
    assert cutoff >= 8 and cutoff & (cutoff-1) == 0
    assert a in (1, 3, 5, 7) and 1 <= height <= 29
    size = height*cutoff//4+1
    modulus = 128*cutoff
    limit = 32*cutoff
    mask = (1 << size)-1
    denominators = {x: geometric(x, size) for x in range(1, limit, 2)}
    inverses = {x: pow(modulus, -1, x) for x in denominators}
    numerator = 0
    active = 0
    for width in odd_offsets(a, 32, limit):
        shift = (width-a)//2
        terms = 0
        for divisor, inverse in inverses.items():
            if divisor == width:
                continue
            start = shift+first_cost(divisor, inverse, width, modulus)
            if start < size:
                assert start >= 0
                terms ^= denominators[divisor] << start
                active += 1
        numerator ^= multiply(terms & mask, denominators[width], size)
    result = multiply(numerator, power(lambert(a, size), -1, size), size)
    diagonal = divisor_series(a, size) ^ (a % 4 == 3)
    indices = [h*cutoff//4 for h in range(height+1)]
    return [result >> i & 1 for i in indices], [diagonal >> i & 1 for i in indices], active


def kernel_row(a, cutoff, height):
    """Original shifted theta row, independently retaining the square input series."""
    stride = 2*cutoff*cutoff
    size = height*stride+1
    offset = max(0, a-4)
    odd = theta(4, a, size, padding=offset)
    squares = sum(1 << (i*i) for i in range(1, isqrt(size+offset)+1))
    # Retain Laurent terms by shifting the origin during multiplication.
    kernel = folded(a, cutoff, (size+offset-1)//4+1)
    shifted = multiply(odd, squares, size+offset)
    result = multiply(shifted, scale(kernel, 4), size+offset) >> offset
    return [(result >> (stride*h)) & 1 for h in range(height+1)]


def check_rows():
    checks = 0
    off_diagonal = {}
    for cutoff, height in ((8, 29), (16, 29), (32, 29), (64, 12)):
        for a in (1, 3, 5, 7):
            off, diag, active = divisor_row(a, cutoff, height)
            off_diagonal[cutoff, a] = off
            row = [u ^ v for u, v in zip(off, diag)]
            assert row == kernel_row(a, cutoff, height)
            for h in range(1, height+1):
                assert diag[h] == diagonal_bit(a, h)
            checks += len(row)
            print("R, a, H, off-diagonal terms", cutoff, a, height, active)
    print("Raw row comparisons", checks)
    return off_diagonal


def diagonal_bit(a, h):
    return sum(h % d == 0 for d in odd_offsets(a, 16, h+1)) % 2


def check_masks(off_diagonal):
    for pairs, heights in MASKS:
        targets = labels(heights)
        assert sum(diagonal_bit(a, h) for a, h in targets) % 2 == 1
        targets ^= {(3 if pairs == QUADRATIC else 1, 1), (5, 1)}
        assert sum(diagonal_bit(a, h) for a, h in targets) % 2 == (pairs == QUADRATIC)
        columns, _, goal = build(pairs)
        for cutoff in (8, 16, 32):
            length = 2*cutoff.bit_length()-1
            row = radix_rows(cutoff**2//3)
            count = 0
            for x in range(cutoff):
                for weight in monomials(row(x)):
                    state = 1
                    for i in range(length):
                        symbol = 2*(x >> i & 1)+(weight >> i & 1)
                        state = apply(state, columns[symbol])
                    count += (state & goal).bit_count() % 2
            bit = sum(off_diagonal[cutoff, a][h] for a, h in targets) % 2
            print("Bands, R, direct hits, off-diagonal bit", len(pairs), cutoff, count, bit)
            assert bit == count % 2


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    check_derivative(512)
    check_masks(check_rows())
    print("CPU seconds", round(process_time()-start, 4))
