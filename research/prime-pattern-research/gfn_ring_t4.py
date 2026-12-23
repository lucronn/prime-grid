"""Probe the cooperative three-slot signed boundary on an idle free T4."""

from pathlib import Path
import sys

import gfn_t4


def columns(source):
    """Specialize the checked named-register columns for a 32-word outer pitch."""
    from gfn_five_sources import _replace

    start = source.index("template<bool Inverse>\n__global__ void __launch_bounds__(512,2) columns")
    end = source.index("__global__ void __launch_bounds__(256,3) middle", start)
    body = source[source.index("    const S q = table->first[0].value;", start):end]
    # Keep all sixteen register offsets literal. Only the narrow side uses
    # the new row pitch. Both sides of the held inverse stay at full pitch.
    for i in range(16):
        for op, offsets, stride in (
            ("src", "inside : outside", "input_pitch"),
            ("dst", "outside : inside", "output_pitch"),
        ):
            prefix = f"{op}[(Inverse ? {offsets})+{i}*32*"
            body = _replace(body, prefix+"4096]", prefix+stride+"]")
    routine = """template<bool Inverse, bool Held>
PAIR_INLINE void ring_columns(U* dst, const U* src, const Bank* table, S* scratch) {
    static_assert(Inverse || !Held);
    constexpr int input_pitch = Inverse ? 4096 : 32;
    constexpr int output_pitch = Held || !Inverse ? 4096 : 32;
    const int lane = threadIdx.x;
    const int outer = column_lane(lane);
    const int outside = lane%16+(outer/16)*(Held ? 4096 : 32);
    const int inside = lane%16+(lane/16)*4096;
"""
    return source[:end]+routine+body+source[end:]


def carry(source):
    """Separate the logical wrap test from the physical output offset."""
    from gfn_five_sources import _replace

    start = source.index("template<int Multiplier>\nDITHER_STEP void emit(")
    end = source.index("#if defined(__CUDACC__)", start)
    original = source[start:end]
    revised = _replace(original, "void emit(", "void emit_at(")
    revised = _replace(revised, "U* dst, uint8_t* next, U n, U i)", "U* dst, U n, U i, U offset)")
    revised = _replace(revised, "    (void)next;\n", "")
    revised = _replace(revised, "dst[j*n+i]", "dst[j*n+offset]")
    return source[:start]+revised+source[start:]


class Trial(gfn_t4.Trial):
    name = "gfn-ring-probe-four"
    driver = Path(__file__).name
    files = (driver, gfn_t4.DRIVER, "gfn_ring_probe.cu", "gfn_ring_kernel.cuh",
             "gfn_dither_ntt.h", "gfn_pair_transform.cuh", "gfn_oriented.cuh",
             "gfn_dither_carry.cuh", "gfn_dither_plan.h")
    identity = {"calibration": name}
    window = 150
    success = "PASS RING PROBE"
    needs_gmp = False

    @classmethod
    def payload(cls):
        import gfn_warp_floor as floor

        packed = floor.rounded.paired.carry
        data = {name: (gfn_t4.DIR/name).read_text() for name in cls.files[:5]}
        data[floor.rounded.LAYOUT] = columns(floor.layout(forward=True, inverse=True))
        data[floor.rounded.ARITHMETIC] = floor.rounded.arithmetic()
        data[packed.KERNEL] = carry(packed.signed_source((gfn_t4.DIR/packed.KERNEL).read_text(), False))
        data[packed.PLAN] = floor.quartet.plan(55_826_137_939, 4, omitted_scale=4)
        return data

    @staticmethod
    def build(compiler, local_gmp):
        gfn_t4.require(compiler in gfn_t4.COMPILERS and not local_gmp, "unexpected probe compiler")
        return ["nvcc", "-ccbin", compiler, "-std=c++17", "-O3", "-arch=sm_75",
                "-Xptxas=-v", "-o", "check", "gfn_ring_probe.cu"]


if __name__ == "__main__":
    if sys.argv[1:] == ["--run"]:
        from gfn_inverse_t4 import run_free

        run_free(Trial)
    else:
        gfn_t4.require("--run" not in sys.argv[1:], "run the free probe with --run alone")
        gfn_t4.main(Trial, __doc__)
