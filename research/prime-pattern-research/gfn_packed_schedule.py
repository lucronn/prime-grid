"""Prefix of the exact order-certificate exponent for the two packed trials."""

from math import prod

import gfn_doubled_order as grid
from gfn_bits import verified_odd
from gfn_five_sources import _replace
from gfn_prepare import power, render_schedule


LOW = 3_256_033_660
HIGH = 3_536_515_844
AXES = {LOW: (62_876, 51_785), HIGH: (68_183, 51_868)}


def components(d):
    if type(d) is not int or d not in AXES:
        raise ValueError("unknown packed test point")
    x, y = AXES[d]
    if x*y != d or x not in grid.LEFT or y not in grid.RIGHT:
        raise ValueError("invalid packed axes")
    return tuple(grid.component(r, 36) for r in grid.factors(x))


def divisor(d):
    return prod(components(d))


def exponent(d):
    """Check the complete odd power, divide exactly, and account for all twos."""
    w = divisor(d)
    twos = (d & -d).bit_length()-1
    core = verified_odd(d >> twos, grid.L)
    odd, remainder = divmod(core, w)
    if remainder or not odd & 1 or odd*w != core:
        raise ArithmeticError("inexact order-certificate exponent")
    if odd >> (odd.bit_length()-413) != prefix(d):
        raise ArithmeticError("incorrect order-certificate prefix")
    return odd, (grid.SHIFT+twos)*grid.L-1


def prefix(d):
    """Enclose D^(2^23)/W, retaining its common 413 high bits."""
    w = divisor(d)
    bounds = power(d, grid.L)
    lower, upper = bounds.lo//w, -(-bounds.hi//w)
    drop = lower.bit_length()-413
    if drop < 0 or lower >> drop != upper >> drop:
        raise ArithmeticError("ambiguous packed exponent prefix")
    return lower >> drop


def schedule(d):
    source = render_schedule(d, prefix(d))
    source = _replace(source, "proth prefix for wrong radix", "order prefix for wrong packed radix")
    return _replace(source, "constexpr unsigned multiplier = prefix.first & 1 ? 3 : 1;",
                    "constexpr unsigned witness = 3;\n"
                    "constexpr unsigned multiplier = prefix.first & 1 ? witness : 1;")
