"""Stage and check the two ways of relocating the first forward products."""

from argparse import ArgumentParser
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from unittest.mock import patch

import gfn_skip_late_weight as late
import gfn_skip_scale_native as base
from gfn_five_sources import _replace


ROOT = Path(__file__).resolve().parent
LAYOUT = base.terminal.rounded.LAYOUT
KERNEL = base.full.carry.KERNEL
RING = base.ring.HEADER


def columns(source):
    """The first two products are already present in the pitched input."""
    pivot = source.index("PAIR_INLINE void ring_columns(")
    old = "        x = column_run<false,1,1>(x,q,table,1+8*(first-2)+(lane&7));"
    pairs = "\n".join(f"        front_pair(x.r{j},x.r{j+8});" for j in range(8))
    source = source[:pivot]+_replace(source[pivot:], old, pairs)
    marker = "template<bool Inverse, int Base>\nPAIR_INLINE ColumnWords layer0("
    return _replace(source, marker, """PAIR_INLINE void front_pair(S& a, S& b) {
    const S x = a, y = b;
    a = S(U(x)+U(y));
    b = S(U(x)-U(y));
}

"""+marker)


def carry(source):
    source = _replace(source, "#include <stdint.h>", '#include <stdint.h>\n#include "gfn_oriented.cuh"')
    source = _replace(source, "template<bool Paired, int A>\nDITHER_STEP void emit_at",
                      "template<bool Paired, int A, bool Weighted=false>\nDITHER_STEP void emit_at")
    source = _replace(source, "U pitch, U index, U offset) {",
                      "U pitch, U index, U offset, const oriented::Root* front=nullptr) {")
    return _replace(source, "        dst[j*pitch+offset] = U(reduce(body,plan.q[j]));",
                    """        S value = reduce(body,plan.q[j]);
        if constexpr (Weighted) {
            const int key = j<6 ? 8*j+(index&7) : 48+j-6;
            value = oriented::times(value,front[key],plan.q[j]);
        }
        dst[j*pitch+offset] = U(value);""")


WEIGHTS = """        // A 16-row block shares its half and its fourth-root sign.
        const bool upper = first_row>=rows/2;
        const int half = 8*((first_row/16)&1);
        if (lane<16) {
            #pragma unroll
            for (int j=0; j<6; j+=2) {
                const auto taps = roots[j+lane/8].front[half+(lane&7)];
                a.front[8*j+lane] = upper ? taps.b : taps.a;
            }
        }
        if (lane<5) {
            const auto root = roots[6+lane].front[half].b;
            // Quotient zero copies the exact lower T representative.
            a.front[48+lane] = upper ? root : oriented::Root{1,0};
        }
"""


def pipeline(source):
    source = _replace(source, "    S edge[warps];", "    S edge[warps];\n    oriented::Root front[53];")
    source = _replace(source, "sizeof(CarryStorage) == 12736", "sizeof(CarryStorage) == 13160")
    source = _replace(source, "int first_row, const uint8_t* parity) {",
                      "int first_row, const uint8_t* parity, const Bank* roots) {")
    source = _replace(source, "    if (lane < width) {\n", "    if (lane < width) {\n"+WEIGHTS)
    source = _replace(source, "a.carry,first_row,parity);", "a.carry,first_row,parity,roots);")
    return _replace(source, "emit_at<true,A>(x,h,previous,current,next,plane,index,local);",
                    "emit_at<true,A,true>(x,h,previous,current,next,plane,index,local,a.front);")


def sources(arm, point):
    data = base.sources(point)
    if arm == "late":
        data[LAYOUT] = late.sources(point)[LAYOUT]
    elif arm in ("packed", "control"):
        import gfn_skip_scale_packed as packed

        return packed.sources(point, scaled=arm == "packed")
    elif arm == "front":
        data[LAYOUT] = columns(data[LAYOUT])
        data[KERNEL] = carry(data[KERNEL])
        data[RING] = pipeline(data[RING])
    else:
        raise ValueError(arm)
    return data


def stage_rows(folder, data):
    """Share the generated carry and its warp simulator between host replays."""
    base.stage(folder, data)
    support = Path(base.simulator.__file__).with_suffix(".cpp").read_text()
    start = support.index("namespace pair_transform {")
    end = support.index("struct Lane {")
    header = support[:start]+'#include "gfn_pair_transform.cuh"\n'+support[end:support.index("namespace {")]
    (folder/"warp.h").write_text(header)
    (folder/"row_lanes.h").write_text(base.simulator.host_rows(data[RING]))


def rows(folder, point, *, data=None, inverse_reference="", forward=True, test_source=None):
    """Run the actual staged carry, comparing one whole 16-row block at a time."""
    if data is None:
        data = sources("front", point)
    stage_rows(folder, data)
    test = test_source if test_source is not None else (ROOT/"gfn_skip_scale_rows.cpp").read_text()
    test = _replace(test, "    int checked = 0, controls = 0;", """    int checked = 0, controls = 0;
    auto roots = std::make_unique<Bank[]>(fields);
    for (int j=0; j<fields; ++j)
        pair_transform::detail::make_roots(&roots[j],plan.q[j]);""")
    test = _replace(test, "storage,first,parity.data());", "storage,first,parity.data(),roots.get());")
    # Apply the ordinary first split to each independent dense result, once
    # as the lower input and once as upper. Choose a zero for the other arm.
    # This checks the scratch words at the split instead of copying its root map.
    if inverse_reference:
        test = _replace(test, "            Lift x;\n            dc::lift_at<false,A>(work.get(),parity.data(),length,i,x,i);",
                        inverse_reference)
    partner = """                if (k>=0) {
                    const int row = i/pitch;
                    const int start = 1+8*((row>>4)&1)+(i&7);
                    for (int j=0; j<fields; ++j) {
                        U& word = expected[j*length+i];
                        pair_transform::detail::ColumnWords x{};
                        (row<rows/2 ? x.r0 : x.r8) = S(word);
                        x = pair_transform::detail::column_run<false,1,1>(x,plan.q[j],&roots[j],start);
                        word = U(x.r0);
                    }
                }
"""
    if forward:
        test = _replace(test, "                last = h;", partner+"                last = h;")
    path = folder/"check.cpp"
    path.write_text(test)
    compiler = [*base.COMPILER, "-I", folder]
    compiler[1] = "-std=c++20"
    binary = folder/"check"
    print(point, base.fingerprint(data))
    run([*compiler, path, "-o", binary], timeout=45, check=True)
    run([binary], timeout=60, check=True)


def stage(folder, arms):
    for arm in arms:
        for point in base.POINTS:
            data = sources(arm, point)
            path = folder/f"{arm}_{point}"
            path.mkdir(parents=True)
            base.stage(path, data)
            print(path.name, base.fingerprint(data))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all row and range checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("task", choices=("stage", "rows", "connected"))
    cli.add_argument("--dir", type=Path)
    args = cli.parse_args()
    if args.task == "stage":
        if not args.dir:
            cli.error("--dir is required for staging")
        stage(args.dir, ("front", "late", "packed", "control"))
    else:
        for point in base.POINTS:
            with TemporaryDirectory() as tmp:
                if args.task == "rows":
                    rows(Path(tmp), point)
                else:
                    with patch.object(base, "terminal", late):
                        base.run_host(Path(tmp), point, "connected")
