"""Generate a signed 32-bit slope and exchange it through one warp shuffle."""

from fractions import Fraction
from pathlib import Path
from random import Random
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_dither_columns_ptx import kernel_bodies
from gfn_dither_device import initializer
from gfn_five_sources import _replace
from gfn_grid_t4 import CASES
from gfn_projection_chain import ROOT, cases, replay
from gfn_ring_banks import EXTRA, KERNEL, RUNTIME, STUB, UNIT, WARP
from gfn_scale_projection import (COFACTORS, FIELDS, GUARD, LARGE, LIMITS, MASS, Q, R, SMALL,
                                  SPLIT, TABLE, UNIT as FRACTION_UNIT, SignedCarry, center,
                                  dot, nearest, total_error)
from gfn_scale_projection_kernel import DENOMINATOR
from gfn_scale_projection_ring import configuration, slim, stage_compact


BASE = (1 << 60)-12203*R
CARRY = "gfn_short_carry.cuh"
PLAN = "gfn_short_plan.h"
SHUFFLE = """
__device__ __forceinline__ int __shfl_sync(unsigned mask, int x, int lane) {
    return __nvvm_shfl_sync_idx_i32(mask,x,lane,31);
}
"""


def relative_error(b):
    numerator = sum(t*abs(center(b, q))*m
                    for t, q, m in zip(LIMITS, FIELDS, COFACTORS, strict=True))
    return Fraction(numerator, b*Q)


def verify_ranges():
    # Check the useful subinterval exactly. Only a feasible value is required.
    error, b = min((relative_error(d), d) for d in
                   ((1 << 60)+u*R for u in range(-16384, 16385)))
    assert b == BASE
    print("B, normalized coefficient error", b, float(error))
    top = dot([nearest(b, q) for q in FIELDS], LIMITS)
    assert top+(1 << 59) < 1 << 63
    assert error+Fraction(top*abs(b-(1 << 60)), b << 60)+GUARD < Fraction(1, 2)
    assert (top+(1 << 59)) >> 60 <= 7 and 7*(b >> 32) < R//2
    limit = (1 << 59)+7*abs(b-(1 << 60))
    packed = (limit+(1 << 28)) >> 29
    scale = nearest(3*Q << 76, b*SMALL**2)
    assert (packed << 29)*1000 < 501*b and packed < R//2
    assert scale < R and packed*scale < 1 << 63
    words = [nearest(b, q) for q in FIELDS]
    assert max(words)+max(LIMITS) < R//2
    assert 5*max(words)**2 < 1 << 63 and 6*max(LIMITS)**2 < 1 << 63
    correction = MASS*(FRACTION_UNIT//2+1)+((packed*scale) >> 17)+FRACTION_UNIT+MASS+1
    assert correction < 1 << 63 and MASS*SPLIT < 1 << 63
    bound = correction//FRACTION_UNIT+1
    for q, t in zip(FIELDS, LIMITS, strict=True):
        numerator = MASS*(q//2)+bound
        z = (numerator+(R//2)*q)//R
        assert numerator < 1 << 63 and z < R//2
        assert t*(q//2)+z*(q//2+1) < (R//2)*q
    print("Top, packed abs, unsigned scale, product, correction", top, packed, scale,
          packed*scale, bound)
    for ratio, width in ((11200, 2), (21216, 4)):
        gap = total_error(b, error, ratio)+Fraction(3*ratio*(1 << 28), b)
        assert gap < Fraction(width, TABLE)
        old = total_error(DENOMINATOR, relative_error(DENOMINATOR), ratio)
        old += Fraction(3*ratio*(1 << 28), DENOMINATOR)
        print("Ratio, old/new 32-bit error bounds, limit", ratio, float(old), float(gap), width/TABLE)
        if ratio == 11200:
            assert old > Fraction(width, TABLE)


def parameters(b, radix, multiplier):
    slope = [nearest(b, q) for q in FIELDS]+[0]
    cross = sum(slope[i]*slope[i+1] for i in range(0, 10, 2))
    factor = nearest(multiplier*Q << 76, b*radix**2)
    return f"{factor}u, "+initializer([initializer(slope), f"{cross}LL"])


def check_projections():
    """Compare signed coordinate projections to exact rational values on both sides of zero."""
    rng = Random(20261221651)
    weights = [nearest(BASE, q) for q in FIELDS]
    limit = int(GUARD*Q)
    inputs = [0, -limit, limit, 1-limit, limit-1]
    inputs.extend(rng.randint(-limit, limit) for _ in range(128))
    seen = negated = wrong_shift = 0
    for c in [SMALL, LARGE]+[(d << shift)**4 for shift, d, _ in CASES.values()]:
        for a in (1, 3):
            plan = SignedCarry(c, a)
            factor = nearest(a*Q << 76, BASE*c*c)
            width = 2 if Q <= 11200*c*c else 4
            for x in inputs:
                for signs in (0, 2047, rng.getrandbits(11)):
                    words = plan.lift(x, signs)
                    top = dot(words[:-1], weights)
                    h = (top+(1 << 59)) >> 60
                    assert dot(words[:-1], COFACTORS)-h*Q == x
                    packed = (top-h*BASE+(1 << 28)) >> 29
                    for sign in (-1, 1):
                        expected = sign*a*x*FRACTION_UNIT
                        projected = (sign*packed*factor) >> 17
                        limit_product = width*FRACTION_UNIT*c*c
                        assert abs(projected*c*c-expected)*TABLE < limit_product
                        negated += abs(projected*c*c+expected)*TABLE >= limit_product
                        damaged = (sign*packed*factor) >> 16
                        wrong_shift += abs(damaged*c*c-expected)*TABLE >= limit_product
                        seen += 1
    assert wrong_shift == negated == seen-48
    print("Projection checks, reversed sign and damaged shift detections", seen, negated, wrong_shift)


def packed_carry(source):
    source = _replace(source, "struct Slope {\n    I hi;", "struct Slope {\n    S hi;")
    source = _replace(source, f"x.t[11]*{DENOMINATOR >> 32};", f"x.t[11]*{BASE >> 32};")
    source = _replace(source, "return {top+I(upper)*4294967296LL};",
                      "return {S((top+I(upper)*4294967296LL+(I(1)<<28))>>29)};")
    source = _replace(source, "    const I v = i ? prev.hi : -prev.hi;",
                      "    const S v = i ? prev.hi : -prev.hi;")
    source = _replace(source, "(v>>32)*I(p.scale)+I((W(U(v))*p.scale)>>32)", "I(v)*I(p.scale)")
    source = _replace(source, "(scaled>>14)", "(scaled>>17)")
    return _replace(source, "__shared__ I hi[threads];", "__shared__ S hi[threads];")


def exchange(source):
    """Replace the regular slope plane, keeping the independent quotient plane."""
    source = _replace(source, "    I hi[entries];", "    S hi[width+warps];")
    source = _replace(source, "sizeof(CarryStorage) == 28288", "sizeof(CarryStorage) == 24128")
    source = _replace(source, "save_slope(a,edge,s);", "save_slope(a,width+lane/2,s);")
    source = _replace(source, "CarryStorage& a, int first_row, int t)",
                      "CarryStorage& a, int first_row, int t, S& edge_slope)")
    source = _replace(source, """    save_slope(a,out,s);
    // All in-place reads by these 16 rows precede the final writes.
    __syncthreads();
    const Slope prev{a.hi[prior]};""", """    // Lane 31 sends its previous tile and retains its current slope.
    const S send = col == 31 ? edge_slope : s.hi;
    const Slope prev{__shfl_sync(0xffffffffu,send,(col+31)&31)};
    edge_slope = s.hi;""")
    source = _replace(source, "    const int id = blockIdx.x;",
                      "    const int id = blockIdx.x;\n    S edge_slope = 0;")
    source = _replace(source, "if (epoch == 1) initialize<A>(work,draws,a.carry,first_row);",
                      """if (epoch == 1) {
                initialize<A>(work,draws,a.carry,first_row);
                edge_slope = a.carry.hi[width+threadIdx.x/width];
            }""")
    return _replace(source, "draws,a.carry,first_row,t);", "draws,a.carry,first_row,t,edge_slope);")


def stage(data, d, shift):
    """Apply to an ordinary sustained trial's generated payload in memory."""
    stage_compact(data, d, shift)
    c = (d << shift)**4
    for a in (1, 3):
        data[PLAN] = _replace(data[PLAN], parameters(DENOMINATOR, c, a), parameters(BASE, c, a))
    data[CARRY] = packed_carry(data[CARRY])
    data[KERNEL] = exchange(slim(data[KERNEL], False))


def check_exchange():
    # A position tag is i+1. An incoming negative tag encodes the negacyclic wrap.
    length = 512*4096
    wrong_edge = wrong_sign = 0
    for row in range(512):
        edge = (row*4096-1) % length+1
        for tile in range(128):
            start = row*4096+32*tile
            current = list(range(start+1, start+33))
            send = current[:31]+[edge]
            wrong_edge += edge != current[-1]
            edge = current[-1]
            for lane in range(32):
                received = send[(lane+31) & 31]
                index = start+lane
                signed = received if index else -received
                assert signed == (index or -length)
                wrong_sign += received != signed
    assert wrong_edge == 65536 and wrong_sign == 1
    print("Position tags, damaged seam and sign detections", length, wrong_edge, wrong_sign)


def validate(folder, point, rng):
    trial = configuration(point)
    data = trial.payload()
    shift, d, _ = CASES[point]
    stage(data, d, shift)
    for name, source in data.items():
        if name.endswith((".h", ".cuh")):
            (folder/name).write_text(source)
    (folder/"cuda_runtime.h").write_text(RUNTIME+WARP+EXTRA+SHUFFLE)
    (folder/"cooperative_groups.h").write_text(STUB)
    flags = [flag for flag in trial.build("g++-13", False) if flag.startswith("-D")]
    seen = set()
    for name, body, ops in kernel_bodies(folder, UNIT, *flags):
        if not name.startswith("_ZN4ring8pipelineILi"):
            continue
        a = int(name.split("ILi")[1][0])
        seen.add(a)
        print(point, a, "virtual instructions, block and warp barriers, indexed shuffles",
              sum(ops.values()), ops["bar.sync"], ops["bar.warp.sync"], ops["shfl.sync.idx.b32"])
        assert ops["bar.sync"] == 6 and ops["bar.warp.sync"] == 1
        assert ops["shfl.sync.idx.b32"] == 1 and "shfl.sync.idx.b32" in body
        assert ops["ld.shared.b64"] == ops["st.shared.b64"] == 0
    assert seen == {1, 3}

    binary = folder/"replay"
    run(["clang++", "-std=c++17", "-O1", "-Wall", "-Wextra", "-Werror",
         "-fsanitize=undefined", "-fno-sanitize-recover=all", f"-DPACKED_D={d}ULL",
         f"-DGFN_BASE_SHIFT={shift}", "-I", folder, ROOT/"gfn_projection_chain.cpp",
         "-o", binary], check=True, timeout=35)
    c = (d << shift)**4
    inputs = list(cases(c, shift, rng))
    # These cases force specific exit digits only for the older quantizer.
    # Compare the actual modular integer and independently audited exits here.
    for case in inputs:
        if case.kind != "long":
            case.kind = "boundary"
    print(point, "paired inputs", len(inputs), dict(replay(binary, c, inputs, rng)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic assertions")
    verify_ranges()
    check_projections()
    check_exchange()
    rng = Random(20261221650)
    with TemporaryDirectory() as tmp:
        for key in ("four", "one"):
            validate(Path(tmp), key, rng)
