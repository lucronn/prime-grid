"""Signed parity recovery, full connected replays and fee comparison for alternating layers."""

from argparse import ArgumentParser
from contextlib import contextmanager
from fractions import Fraction as F
from math import prod
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from unittest.mock import patch

import gfn_pair_boundary as boundary
import gfn_pair_envelope as envelope
import gfn_pair_kernel as carry
import gfn_skip_layers as skip
from gfn_dither import DELTA, SCALE, SPLIT, UNIT, center, nearest
from gfn_dither_device import initializer
from gfn_five_sources import _replace
from gfn_grid_t4 import CASES
from gfn_skip_layers import FIELDS, GUARD, LARGE, N, Q, R, SMALL, padded_host, rounded
from gfn_warp_quartet import plan as control_plan


@contextmanager
def field_plans():
    """Temporarily bind the existing host generators to one field set in this test process."""
    subset = FIELDS[-6:]
    product = prod(subset)
    with (patch.multiple(envelope, FIELDS=FIELDS, Q=Q, COFACTORS=tuple(Q//q for q in FIELDS)),
          patch.multiple(carry, FIELDS=FIELDS),
          patch.multiple(boundary, FIELDS=FIELDS, SUBSET=subset, PRODUCT=product,
                         COFACTORS=tuple(product//q for q in subset))):
        boundary.bounds()
        yield


def lift_ranges(raw, h_limit):
    """Prove word safety even when the matching parity selects an incorrect lift."""
    total = sum(F(t, q) for t, q in zip(raw, FIELDS, strict=True))
    mass = sum(raw)+h_limit
    assert F(mass, SCALE) < DELTA
    assert max(raw)+max(max(FIELDS)//2, UNIT//2+1) < R//2
    assert 6*max(raw)**2 < 1 << 63
    # High slope constants are within one of their exact values at 30 bits.
    ceiling = 31630*UNIT
    assert F(ceiling, min(FIELDS))+1 < UNIT//2048
    top = h_limit*ceiling+mass
    assert top < 1 << 55 and nearest(1 << 56, 5443*UNIT) < R//2
    error = F(mass+SPLIT, 5443*UNIT)+F(top+SPLIT, 1 << 57)
    assert error < 1-GUARD and total+error < h_limit
    high = mass*(UNIT//2+1)+top+h_limit*ceiling+UNIT+mass
    assert high < 1 << 63 and mass*SPLIT < 1 << 63
    correction = high//UNIT+1
    outputs = []
    for t, q in zip(raw, FIELDS, strict=True):
        numerator = mass*(q//2)+correction
        assert numerator < 1 << 63
        z = (numerator+R//2*q)//R
        assert z < R//2
        output = t*(q//2)+z*(q//2+1)
        assert output < min(1 << 63, R//2*q)
        outputs.append((z, (output+R//2*q)//R))
    print("Mass, sum of ratios, estimate error bound, |adjustment|, |quotient|, |output|",
          mass, float(total), float(error), correction, *map(max, zip(*outputs, strict=True)))


def ranges():
    assert 5443*LARGE**2 < Q < 10543*SMALL**2
    assert all(q*(2-q) % R == 1 for q in FIELDS)
    lift_ranges([(q*R+q*q)//(2*R) for q in FIELDS], 7)
    # Signed 32-bit inputs may range up to R/2 in magnitude after damage.
    lift_ranges([(q+q//2)//2 for q in FIELDS], 9)


def recovery(weights):
    folded = [f"{w*(2-q)%R}u" for w, q in zip(weights, FIELDS, strict=True)]
    return initializer(weights)+", "+initializer(folded)


def plan(d, shift):
    """Use n/8 in place of n/2 in the paired recovery constant."""
    with field_plans():
        weights = envelope.SignedCarry((d << shift)**4, 1).weights
        new = [center(4*w, q) for w, q in zip(weights, FIELDS, strict=True)]
        for w, q in zip(new, FIELDS, strict=True):
            assert (w*(Q//q)*(N//8)-R**6) % q == 0
        return "".join(_replace(carry.specialization(d, m, shift=shift), recovery(weights),
                                 recovery(new)) for m in (1, 3))


def stage(folder, d, shift):
    skip.stage(folder)
    (folder/carry.KERNEL).write_text(carry.signed_source((carry.ROOT/carry.KERNEL).read_text(), True))
    (folder/carry.PLAN).write_text(plan(d, shift))
    with field_plans():
        refresh = _replace(boundary.refresh_source(), "(void)parity;\n    (void)next;",
                           "next[i] = uint8_t(parity[i] ^ (U(incoming)&1));")
        export = _replace(boundary.export_source(), "(void)parity;\n    return in_range(u,v)",
                          "return parity[i] == (U(u)&1) && in_range(u,v)")
        (folder/"gfn_dither_refresh.cuh").write_text(refresh)
        (folder/"gfn_dither_export.cuh").write_text(rounded.grid_export(export, d, shift))
        (folder/"gfn_refresh_plan.h").write_text(boundary.refresh_plan(d, shift=shift))
        (folder/"gfn_export_plan.h").write_text(boundary.export_plan(d, shift=shift))


def extremes():
    with field_plans():
        source = carry.host_check(True)
    source = _replace(source, "495*product/1000", "995*product/1000")
    assert source.count("Z(PACKED_D)<<8") == 4
    source = source.replace("Z(PACKED_D)<<8", "Z(PACKED_D)<<GFN_BASE_SHIFT")
    return _replace(source, "W(size/2)", "W(size/8)")


def connected():
    """Track parity alongside signed field words at each boundary and after each step."""
    source = rounded.paired.CONNECTED.read_text()
    source = _replace(source, "using Draws = std::vector<uint16_t>;",
                      "using Draws = std::vector<uint16_t>;\nusing Parity = std::vector<uint8_t>;")
    source = _replace(source, "void refresh_image(Image& state,", "void refresh_image(Image& state, Parity& parity,")
    source = _replace(source, "void step(Image& state,", "void step(Image& state, Parity& parity,")
    source = _replace(source, "int verify(Image& state, const Reference& ref)",
                      "int verify(Image& state, Parity& parity, const Reference& ref)")
    assert source.count("Image output(fields*size);") == source.count("state.swap(output);") == 2
    source = source.replace("Image output(fields*size);", "Image output(fields*size);\n    Parity next(size);")
    source = source.replace("state.swap(output);", "state.swap(output);\n    parity.swap(next);")
    source = source.replace("state.data(),nullptr,", "state.data(),parity.data(),")
    source = _replace(source, "nullptr,block,lane,shared", "next.data(),block,lane,shared")
    source = _replace(source, "nullptr,size,start+lane-2", "next.data(),size,start+lane-2")
    source = _replace(source, "    state.back() ^= 1;\n    assert(!valid(size-1));", """    parity.back() ^= 1;
    assert(!valid(size-1));
    parity.back() ^= 1;
    state.back() ^= 1;
    assert(!valid(size-1));""")
    # The fixture starts every digit at C²/2+1, an odd integer.
    source = _replace(source, "auto state = initial();", "auto state = initial();\n    Parity parity(size,1);")
    source = source.replace("(state,draws", "(state,parity,draws")
    source = source.replace("verify(state,ref)", "verify(state,parity,ref)")
    assert "nullptr," not in source
    return source


def run_host(folder, only):
    compiler = [*rounded.paired.COMPILER, "-I", folder, "-I", rounded.ROOT]
    programs = []
    if only in (None, "extremes"):
        programs.append(("extremes", extremes(), []))
    if only in (None, "connected"):
        skip.stage(folder)
        host = folder/"square.cpp"
        host.write_text(padded_host(True, row=True))
        obj = folder/"square.o"
        run([*compiler, "-DDITHER_COMBINED", "-c", host, "-o", obj], check=True, timeout=40)
        programs.append(("connected", connected(), [obj]))
    for shift, d, _ in CASES.values():
        stage(folder, d, shift)
        for label, source, extra in programs:
            program = folder/(label+".cpp")
            binary = folder/label
            program.write_text(source)
            run([*compiler, f"-DPACKED_D={d}UL", f"-DGFN_BASE_SHIFT={shift}", "-isystem",
                 "/opt/homebrew/include", "-L/opt/homebrew/lib", program, *extra,
                 "-lgmpxx", "-lgmp", "-o", binary], check=True, timeout=40)
            run([binary], check=True, timeout=60)
            print("Passed", label, shift, d)


def compiler(folder):
    original, candidate = skip.compiler(folder)
    threads = ((N+253)//254)*256
    old = carry.signed_source((carry.ROOT/carry.KERNEL).read_text(), False)
    for shift, d, _ in CASES.values():
        (folder/carry.KERNEL).write_text(old)
        (folder/carry.PLAN).write_text(control_plan(d, shift, omitted_scale=4))
        prior = carry.count(folder, d)
        stage(folder, d, shift)
        after = carry.count(folder, d)
        for m in (1, 3):
            base = original+threads*prior[m]
            revised = candidate+threads*after[m]
            print("Shift, multiplier, carry, whole step, reduction %", shift, m,
                  prior[m], after[m], base, revised, 100*(1-revised/base))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable signed carry checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--only", choices=("compiler", "extremes", "connected"))
    args = parser.parse_args()
    ranges()
    with TemporaryDirectory() as tmp:
        if args.only in (None, "compiler"):
            compiler(Path(tmp))
        if args.only != "compiler":
            run_host(Path(tmp), args.only)
