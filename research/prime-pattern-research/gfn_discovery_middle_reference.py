"""Extend the pinned d=484 schedule through four connected mixed intervals."""

from hashlib import sha256
import re

from flint import arb, ctx
import gmpy2 as mp

import gfn_discovery_joint_reference as joint
import gfn_discovery_parity_schedule as schedule
from gfn_five_sources import _replace


HEAD = 6365
TRIPLES = (800, 812, 801, 800)
PREFIX = "9bcfc0cec2d8c6f881554f2d8069420d25ce80f78e1edf952d69d72e1cc0ad65"


def exponent(p):
    """Use the odd part of C^N / (2 S² 11^11) from the parity schedule."""
    # C = 4·121·S. Removing the trailing 2N-1 zeros leaves (121 S)^(N-2)/11^7.
    drop = joint.EXPONENT_BITS-(2*schedule.N-1)-HEAD
    with ctx.workprec(HEAD+192):
        scaled = arb(121*p.s)**(schedule.N-2) / (arb(2)**drop * 11**7)
        prefix = scaled.floor().unique_fmpz()
    if prefix is None:
        raise ArithmeticError("Ambiguous leading exponent bits")
    return bin(int(prefix))[2:]


def check_header(header):
    """Check the original witness and bound the unsplit power in both directions."""
    bits, = re.findall(r'constexpr char exponent_bits\[\] = "([01]+)";', header)
    if len(bits) != HEAD or sha256(bits.encode()).hexdigest() != PREFIX:
        raise ValueError("Unexpected four-interval exponent prefix")
    joint.check_header(_replace(header, bits, bits[:joint.HEAD]))
    p = joint.plan()
    for rounding in (mp.RoundDown, mp.RoundUp):
        with mp.context(precision=HEAD+192, round=rounding):
            power = mp.mpfr(p.radix)**schedule.N / (2*(p.radix//484)**2*11**11)
            mantissa, shift = power.as_mantissa_exp()
            width = mantissa.bit_length()
            if width+shift != joint.EXPONENT_BITS or int(mantissa) >> (width-HEAD) != int(bits, 2):
                raise ArithmeticError("Directed MPFR prefix disagrees with the schedule")
    width = 48*schedule.MIXED
    intervals = range(1+schedule.WARM, HEAD, width)
    if tuple(bits[i:i+width].count("1") for i in intervals) != TRIPLES:
        raise ValueError("Unexpected tripling counts")
    return bits


def adapt(data):
    """Extend the joint trial in place once both source anchors have been checked."""
    header, prepare = joint.parent.HEADER, joint.parent.PREPARE
    p = joint.plan()
    expanded = _replace(data[header], joint.exponent(p), exponent(p))
    check_header(expanded)
    updated = _replace(data[prepare], f"sizeof(exponent_bits)=={joint.HEAD+1}",
                       f"sizeof(exponent_bits)=={HEAD+1}")
    data[header] = expanded
    data[prepare] = updated
