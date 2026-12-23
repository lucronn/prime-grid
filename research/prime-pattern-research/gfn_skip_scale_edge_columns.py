"""Replay the packed cooperative column bodies and inspect their named barriers."""

from argparse import ArgumentParser
from pathlib import Path
import re
from subprocess import run
from tempfile import TemporaryDirectory

import gfn_skip_scale_edge as edge
from gfn_five_sources import _replace
from gfn_skip_counts import instructions, opcode
from gfn_skip_root_stalls import controls
from gfn_skip_slope_counts import target


def section(source, begin, end):
    start = source.index(begin)
    return source[start:source.index(end, start)]


def header(data):
    ring = data[edge.native.ring.HEADER]
    layout = data["gfn_pair_transform.cuh"]
    assert ring.count('asm volatile("barrier.sync 2, 512;" ::: "memory");') == 1
    assert ring.count("grid.sync()") == 1 and "if (epoch) grid.sync();" in ring
    assert "extern __shared__ Storage storage[];" in ring
    assert "const bool carry = upper && id < carry_blocks;" in ring
    assert "const bool upper = physical >= threads;" in ring
    assert "for (int epoch=0; epoch<tiles+2; ++epoch)" in ring
    assert "else if (physical < threads+threads/2)" in ring
    assert "const int limit = epoch+block_threads;" in ring
    for column, actual in (("column_id", "id"), ("column_thread", "physical")):
        assert f'asm volatile("min.u32 %0, %1, %2;" : "=r"({column}) : "r"({actual}), "r"(limit));' in ring
    assert "const auto task = ports(work,scratch,column_id,upper,epoch);" in ring
    assert "const int lane = virtual_lane(column_thread%threads,upper);" in ring
    assert "const Bank* bank = roots+task.field;" in ring
    assert "S* tile = storage[upper].column;" in ring
    assert "CarryStorage& state = storage[1].carry;" in ring
    # Confirm the CPU exchange body receives precisely the device partner words.
    pairs = re.findall(r"y\.(r\d+) = __shfl_xor_sync\(0xffffffffu,x\.(r\d+),16\);", layout)
    assert len(pairs) == 16 and pairs == re.findall(r"y\.(r\d+) = partner\.(r\d+);", layout)
    mapping = section(ring, "constexpr int threads", "__device__ __forceinline__ void save")
    mapping = mapping.replace("dither_carry::", "pair_transform::")
    mapping += section(ring, "// Eight consecutive columns", "template<int A>\n__global__")
    mapping = mapping.replace("__device__ __forceinline__", "inline")
    slots = section(layout, "template<int Stride>\nPAIR_INLINE int column_slot", "template<bool Inverse>\n__global__")
    packed = section(layout, "template<int Stride>\nPAIR_INLINE int packed_slot",
                     "__global__ void __launch_bounds__(256,3) middle")
    packed = _replace(packed, "PAIR_INLINE void ring_columns(", "Thread ring_columns(")
    packed = _replace(packed, "S* scratch, int lane, bool narrow)",
                      "Shared& scratch, int lane, bool narrow, ColumnWords* peer, int u, bool damage)")
    sync = """if (narrow) asm volatile("barrier.sync 3, 256;" ::: "memory");
        else asm volatile("barrier.sync 1, 512;" ::: "memory");"""
    assert packed.count(sync) == 2
    packed = packed.replace(sync, "co_yield (narrow ? Stage::narrow : Stage::wide);")
    for inverse, arg in (("true", "y"), ("false", "x")):
        dest = "x" if arg == "y" else "y"
        packed = _replace(packed, f"{dest} = exchange<{inverse}>({arg},lane);",
                          f"""peer[u] = {arg};
        co_yield Stage::exchange;
        {dest} = exchange<{inverse}>({arg},lane,peer[u^(damage ? 8 : 16)]);""")
    return ("namespace mapping {\nusing U = uint32_t;\nusing S = int32_t;\n"+mapping+
            "}\nnamespace pair_transform::detail {\n"+(slots+packed).replace("PAIR_INLINE", "inline")+"}\n")


def replay(path, data, scaled):
    for name in ("gfn_pair_transform.cuh", "gfn_oriented.cuh", "gfn_dither_ntt.h"):
        (path/name).write_text(data[name])
    host = edge.native.terminal.host if scaled else edge.native.wings.host
    reference = host(True, row=True).split("template<int From, int To, bool Forward>")[0]
    reference = _replace(reference, "first<4096; first+=16", "first<32; first+=16")
    (path/"reference.h").write_text(reference+"} // namespace\n")
    (path/"packed.h").write_text(header(data))
    exe = path/"packed"
    run(["clang++", "-std=c++20", "-O1", "-Wall", "-Wextra", "-Werror",
         "-fsanitize=undefined", "-fno-sanitize-recover=all", "-I", path,
         Path(__file__).with_suffix(".cpp"), "-o", exe], check=True, timeout=20)
    run([exe], check=True, timeout=15)


def barriers(code):
    sites = [(i, line) for i, line in enumerate(code) if opcode(line) == "BAR.SYNC"]
    assert [int(line.split()[1].strip(","), 16) for _, line in sites] == [0,0,1,3,1,3,1,3,2,0,1,2,3]
    assert sites[8][1] == sites[11][1] == "BAR.SYNC 0x2, 0x200"
    predicate, = [line for line in code[:100] if line.startswith("ISETP.GT.AND P1,")]
    assert predicate.endswith(", 0x1ff, PT")
    lane = predicate.split()[3].rstrip(",")
    assert f"S2R {lane}, SR_TID.X" in code[:code.index(predicate)]
    direct = [s for s in code if opcode(s) == "SHFL.BFLY" and s.endswith(", 0x10, 0x1f")]
    assert len(direct) == 24
    for j in (2, 4, 6):
        wide = sites[j][0]
        assert code[wide-2] == "@P1 BRA "+hex((wide+2)*16)
        assert code[wide+1] == "BRA "+hex((wide+4)*16)
        assert opcode(code[wide+4]) == "BSYNC"
        for pc, number, count in ((wide, 1, 512), (wide+3, 3, 256)):
            assert code[pc] == f"BAR.SYNC {hex(number)}, {hex(count)}"
            assert code[pc-1].startswith("BRA.DIV ")
            entry = target(code[pc-1])
            assert opcode(code[entry+2]) == "CALL.REL.NOINC"
            helper = target(code[entry+2])
            call_barrier = code[helper+2]
            assert call_barrier.startswith(f"BAR.SYNC {hex(number)}, R")
            register = call_barrier.split()[-1]
            assert code[entry] in (f"MOV {register}, {hex(count)}",
                                   f"IMAD.MOV.U32 {register}, RZ, RZ, {hex(count)}")
            assert code[entry+3] == code[wide+1]


def device(folder, data):
    assert all((folder/name).read_text() == text for name, text in data.items())
    kernels = instructions((folder/"assembly.txt").read_text(), False)
    assert kernels == instructions((folder/"second.txt").read_text(), True)
    controls(folder, kernels)
    compiler = (folder/"compiler.txt").read_text().split("Compiling entry function '")
    report = (folder/"resource.txt").read_text()
    multipliers = set()
    for name, code in kernels.items():
        if "8pipeline" not in name:
            continue
        multipliers.add(int(name.split("ILi")[1][0]))
        entry, = [piece for piece in compiler if piece.startswith(name+"' for 'sm_75'")]
        assert "0 bytes stack frame, 0 bytes spill stores, 0 bytes spill loads" in entry
        assert "Used 64 registers, used 4 barriers" in entry
        assert re.search(rf"Function {name}:\s+REG:64 STACK:0 SHARED:0 LOCAL:0", report)
        barriers(code)
    assert multipliers == {1, 3}


def audit(root):
    with TemporaryDirectory() as tmp:
        for scaled in (False, True):
            reference = None
            for point in ("one", "four"):
                data = edge.sources(point, scaled=scaled)
                name = ("packed" if scaled else "control")+"_"+point
                print(name, flush=True)
                device(root/name, data)
                # The unscaled control has the same arithmetic in both builds.
                common = (header(data), data["gfn_pair_transform.cuh"], data["gfn_oriented.cuh"])
                if common != reference:
                    replay(Path(tmp), data, scaled)
                    reference = common


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("built", type=Path)
    audit(parser.parse_args().built)
