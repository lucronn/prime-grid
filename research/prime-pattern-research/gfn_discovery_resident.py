"""Generate and replay the resident eight-column boundary against the K square."""

from argparse import ArgumentParser
from pathlib import Path
import re
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_discovery_centered_pair import variant
from gfn_discovery_parity_chain import stage
from gfn_discovery_parity_extremes import setup
from gfn_discovery_parity_kernel import ROOT, kernel, rounded, sources
from gfn_dither_columns_ptx import kernel_bodies
from gfn_five_sources import _replace


HEADER = "gfn_discovery_resident.cuh"
LAYOUTS = {"original": 0, "fresh": 0, "two": 2, "four": 4}


def phase(source):
    """Reuse the unrolled field arithmetic, changing only the two interfaces."""
    start = source.index("template<bool Before, bool Inverse, bool Held>")
    end = source.index("\n}\n", start) + 3
    body = source[start:end]
    head = body[:body.index("#if !defined")]
    body = _replace(body, head, """template<int Width, bool Before, bool Inverse>
STRIP_INLINE void phase(U* image, S* stripe, const Bank* table, S* scratch, int lane
""")
    first = body.index("    static_assert")
    last = body.index("    const int first =")
    body = body[:first] + """    using namespace pair_transform::detail;
    const S q = table->first[0].value;
    const int outer = column_lane(lane);
    const int inside = lane%16+(lane/16)*32;
    const int outside = resident::slot<Width>(outer/16,lane%16);
""" + body[last:]
    for i in range(16):
        read = f"src[(Inverse ? inside : outside)+{i}*32*input_pitch]"
        write = f"dst[(Inverse ? outside : inside)+{i}*32*output_pitch]"
        global_word = f"image[inside+{i}*1024]"
        shared_word = f"stripe[outside+{i}*32*Width]"
        body = _replace(body, f"S({read})", f"Inverse ? S({global_word}) : {shared_word}")
        body = _replace(body, f"{write} = U(x.r{i});",
                        f"if constexpr (Inverse) {shared_word} = x.r{i};\n"
                        f"        else {global_word} = U(x.r{i});")
    body, count = re.subn(r"\b(?:column_)?slot<(16|256)>", r"resident::transpose<Width,\1>", body)
    assert count == 68
    return body


def payload(base=None, layout="four"):
    data = variant(sources() if base is None else base, "skipped")
    data["resident_phase.inc"] = phase(data[rounded.LAYOUT])
    header = (ROOT/HEADER).read_text()
    header = _replace(header, "constexpr int staged_fields = 4;",
                      f"constexpr int staged_fields = {LAYOUTS[layout]};")
    if layout == "original":
        header = _replace(header, "return int(__shfl_xor_sync(0xffffffffu,unsigned(threadIdx.x),0));",
                          "return int(threadIdx.x);")
    data[HEADER] = header
    code = data[kernel.CARRY]
    start = code.index("template<int A>\nDIRECT_STEP First recover(")
    end = code.index("\n}\n", start) + 3
    recover = code[start:end]
    direct = _replace(recover, "First recover(const U* input, int stride, const uint8_t* parity, U index)",
                      "First resident_recover(const U* input, int stride, U diagonal)")
    direct = _replace(direct, "    const U diagonal = (index&1) ? 0u : U(parity[index/2]^parity[index/2+(1u<<20)]);\n", "")
    data[kernel.CARRY] = code[:end] + direct + code[end:]
    return data


def prepare_host(folder, retimed, layout):
    if retimed:
        import gfn_discovery_parity_retime as timing

        trace = timing.make_trace(128)
        schedule = timing.shift.packed(trace, inverse_first=True)
        assert timing.check_words(trace, schedule) == (128, timing.PEAKS)
        data = payload(timing.staged(schedule), layout)
    else:
        data = payload(layout=layout)
    stage(folder, data)
    old = (ROOT/"gfn_discovery_parity_chain.cpp").read_text()
    old = old[:old.index("int main() {")]
    old = _replace(old, "void witness_wrap(", "template<class Probe>\nvoid witness_wrap(")
    old = _replace(old, "Draws& draws) {\n    static_assert(exponent_bits",
                   "Draws& draws, Probe probe) {\n    static_assert(exponent_bits")
    old = _replace(old, "    tile(image,inverse);", "    probe(true);\n    tile(image,inverse);")
    old = _replace(old, "        check_sparse(image,next,draw==1212);",
                   "        check_sparse(image,next,draw==1212);\n        probe(false);")
    (folder/"oracle.hpp").write_text(old)


def compile_device(folder, layout):
    setup(folder, payload(layout=layout))
    source = f"#include <cooperative_groups.h>\n#include <{HEADER}>\n"
    for a in (1, 3):
        source += f"""template __global__ void resident::pipeline<{a}>(
            unsigned*, const pair_transform::Bank*, const uint16_t*, const uint8_t*, uint8_t*);
"""
    found = 0
    for name, body, ops in kernel_bodies(folder, source):
        if "pipeline" not in name:
            continue
        found += 1
        loads = {op: v for op, v in ops.items() if op.startswith(("ld.global", "st.global"))}
        print(name, "virtual sites, block barriers, shuffles, memory", ops.total(),
              ops["bar.sync"], ops["shfl.sync.bfly.b32"], loads)
        assert ".local " not in body and "call.uni" not in body
    assert found == 2


def host_replay(folder, retimed, layout):
    prepare_host(folder, retimed, layout)
    binary = folder/"resident"
    run(["clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
         "-fsanitize=undefined", "-fno-sanitize-recover=all", "-I", folder, "-I", ROOT,
         "-isystem", "/opt/homebrew/include", "-L/opt/homebrew/lib",
         Path(__file__).with_suffix(".cpp"), "-lgmpxx", "-lgmp", "-o", binary],
        check=True, timeout=60)
    run([binary], check=True, timeout=90)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable permutation and arithmetic checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("test", choices=("host", "retimed", "device"))
    cli.add_argument("--layout", choices=LAYOUTS, default="four")
    args = cli.parse_args()
    with TemporaryDirectory() as tmp:
        if args.test == "device":
            compile_device(Path(tmp), args.layout)
        else:
            host_replay(Path(tmp), args.test == "retimed", args.layout)
