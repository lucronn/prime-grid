"""Test a tile permutation against B and an unchanged-layout address rewrite.

Build all three launch paths from the archived public d=484 composite.
The two resident schedules share one constant image with disjoint slots.
Only physical storage is permuted. No reference checkpoint is rewritten.
"""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import re
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_discovery_match_preflight import DECLARATIONS
from gfn_discovery_match_t4 import manifest
from gfn_discovery_middle_reuse_sass import SYMBOLS
from gfn_discovery_mont_pair import FUNNEL
import gfn_discovery_shift_launch as sdk
from gfn_dither_columns_ptx import kernel_bodies
from gfn_family_column_ordinal import check_addresses, middle, table
from gfn_family_packet_stream import DIGESTS, SOURCE
from gfn_family_spacing_check import exponent, plan
from gfn_family_spacing_launch import recorder
from gfn_five_sources import _replace


UNIT = "gfn_discovery_match_trial.cu"
LINK = "gfn_family_column_link.cu"
COLUMN = "gfn_skipped_pair_transform.cuh"
DISPATCH = "gfn_skipped_dispatch.cuh"
EXIT = "gfn_discovery_direct_exit.cuh"
RING = "gfn_skipped_direct_ring.cuh"
MIDDLE = "gfn_reuse_transform.cuh"
TABLE = "gfn_family_column.inc"
ROTATED = "gfn_family_ordinal.inc"
ORIGINAL = "79f3bd5b6d25e4a6934ca7734b8d35d9d3ec8a8d005bec07778b3189bfc02b6b"


def middle_kernels(source):
    """Keep B intact and use the same groups and shifts for both challengers."""
    prefix = "__global__ void __launch_bounds__(256,3) "
    start = source.index(prefix+"negate(")
    control = source.index(prefix+"both(")
    result = middle(source)
    body = result[control:result.index("\n}", control)+2]
    assert body.startswith(prefix+"both(")
    rotated = _replace(body, " both(", " rotated(")
    grouped = _replace(body, " both(", " grouped(")
    grouped = _replace(grouped, "int pitch = fields*16384;", "int pitch = 8*fields*16384;")
    grouped = _replace(grouped, "(permuted >> 5)*16*fields", "(permuted >> 5)*fields")
    return source[:start]+grouped+"\n"+rotated+"\n"+source[control:]


def outside(data):
    """Standalone forward ingress, inverse egress and the final carry."""
    signature = "__global__ void __launch_bounds__(512,2) columns("
    body = _replace(data[COLUMN], "template<bool Inverse>\n"+signature,
                    "template<bool Inverse, bool Rotated=false>\n"+signature)
    data[COLUMN] = _replace(body, "const int base = ((blockIdx.x/2)*fields+field)",
                            """const int logical = blockIdx.x/2;
    const int physical = Rotated ? (logical%8)*16+logical/8 : logical;
    const int base = (physical*fields+field)""")
    body = _replace(data[EXIT], "template<U Size=size, U Pitch=pitch>",
                    "template<U Size=size, U Pitch=pitch, bool Rotated=false>")
    body = _replace(body, "return tile*fields*plane+", """static_assert(!Rotated || Pitch==4096);
        const U physical = Rotated ? 16*(tile&7)+(tile>>3) : tile;
        return physical*fields*plane+""")
    body = _replace(body, "template<int A>\n__global__", "template<int A, bool Rotated=false>\n__global__")
    assert body.count("Layout<>::") == 3
    data[EXIT] = body.replace("Layout<>::", "Layout<size,pitch,Rotated>::template ")


def pipelines(data):
    """Replace the unused direct pipeline with a second resident instantiation."""
    data[ROTATED] = table(data[TABLE])
    ring = _replace(data[RING], "int first, int t, S& edge", "int first, int t, int scaled, S& edge")
    data[RING] = _replace(ring, "work+t*fields*plane+row*width+col",
                          "work+(scaled*(fields*plane/16)+row*width+col)")
    dispatch = _replace(data[DISPATCH], "gfn_aligned_octet_dispatch.inc", ROTATED)
    start = dispatch.index("template<int A>\n__global__")
    end = dispatch.index("#endif", start)
    dispatch = dispatch[:start]+dispatch[end:]
    dispatch = _replace(dispatch, "template<int A>\n__global__", "template<int A, bool Rotated>\n__global__")
    assert dispatch.count("dispatch_words[1]") == 2
    dispatch = dispatch.replace("dispatch_words[1]", "dispatch_words[Rotated ? 0 : 1]")
    data[DISPATCH] = _replace(dispatch, "first,t,edge_slope,parity,next);",
                              "first,t,Rotated ? int(word&0x7f0u) : t*16,edge_slope,parity,next);")
    header = "gfn_family_column_link.cuh"
    for factor in (1,3):
        data[header] = _replace(data[header], f"Kernel k{factor}();", f"Kernel r{factor}();")
        data[LINK] = _replace(data[LINK], f"resident::pipeline<{factor}>",
                              f"resident::pipeline<{factor},false>")
        data[LINK] = _replace(data[LINK], f"k{factor}() {{ return folded_ring::pipeline<{factor}>;",
                              f"r{factor}() {{ return resident::pipeline<{factor},true>;")


def specialize(text, arm):
    """Select the same handles for the launch, occupancy check and host recorder."""
    assert arm in ("rotated", "grouped")
    text = text.replace("both_segment", arm+"_segment").replace("detail::both", "detail::"+arm)
    if arm == "rotated":
        for flag in ("false","true"):
            text = text.replace(f"kernels::columns<{flag}>", f"kernels::columns<{flag},true>")
        for factor in (1,3):
            text = text.replace(f"direct_exit::carry<{factor}>", f"direct_exit::carry<{factor},true>")
            text = text.replace(f"column_entry::s{factor}()", f"column_entry::r{factor}()")
    return text


def sources(*, scaled=True):
    data = {p.name:p.read_text() for p in SOURCE.iterdir() if p.suffix in {".cu",".cuh",".inc",".h"}}
    assert manifest(data) == ORIGINAL
    assert all(sha256(data[name].encode()).hexdigest()==digest for name,digest in DIGESTS.items())
    outside(data)
    pipelines(data)
    if not scaled:
        data[RING] = _replace(data[RING], "int t, int scaled", "int t, int physical")
        data[RING] = _replace(data[RING], "work+(scaled*(fields*plane/16)+row*width+col)",
                              "work+physical*fields*plane+row*width+col")
        data[DISPATCH] = _replace(data[DISPATCH], "int(word&0x7f0u) : t*16", "int((word>>4)&127u) : t")
    data[MIDDLE] = '#include "gfn_skipped_pair_transform.cuh"\n'+middle_kernels(data[MIDDLE])
    body = data[UNIT]
    for old, arm, code, symbol in (("folded","grouped","K","G"), ("negate","rotated","N","R")):
        data[f"gfn_{arm}_segment.cuh"] = specialize(data["gfn_both_segment.cuh"], arm)
        previous = "skipped" if old=="folded" else old
        body = _replace(body, f'gfn_{previous}_segment.cuh', f'gfn_{arm}_segment.cuh')
        assert body.count(old+"_segment::") == 2
        body = body.replace(old+"_segment::", arm+"_segment::")
        body = body.replace(f"'{code}'", f"'{symbol}'")
    first = body.index("constexpr char order")
    end = body.index("constexpr int threes", first)
    order = body[first:end].replace("K","G").replace("N","R")
    body = body[:first]+order+body[end:]
    body = _replace(body, "rotated_segment::resources,folded_transform::roots,\n"
                    "                         column_entry::s1(),column_entry::s3()",
                    "rotated_segment::resources,folded_transform::roots,\n"
                    "                         column_entry::r1(),column_entry::r3()")
    body = _replace(body, "PASS STAGED MIDDLE", "PASS ORDINAL COMPARISON")
    assert body.count("column_lift::record(")==3 and body.count("comparison.verify(reference);")==1
    data[UNIT] = body
    # The separate warm-up still consumes the original direct dispatch image.
    for name in ("gfn_skipped_segment.cuh", "gfn_negate_segment.cuh"):
        del data[name]
    return data


def rows(text):
    return [list(map(int, row.split(","))) for row in re.findall(r"\{([\d, ]+)\}", text)]


def verify_table(data):
    """Reconstruct original locations by unrotating each physical tile number."""
    normal, changed = rows(data[TABLE]), rows(data[ROTATED])
    assert len(normal) == len(changed) == 40
    def logical(t):
        return (t >> 4) | ((t & 15) << 3)

    jobs, carriers, flipped = set(), 0, 0
    for block, (a, b) in enumerate(zip(normal, changed, strict=True)):
        assert len(a)==len(b)==143 and b[-1]==a[-1]
        cursor = 0
        for word, new in zip(a[:-1], b[:-1], strict=True):
            assert word & 0xff00000f == new & 0xff00000f
            t, physical = new >> 24, (new >> 4) & 127
            if t != 255:
                assert block>=8 and logical(physical) == t == cursor
                carriers += 1
                cursor += 1
                flipped += (physical ^ t) & 1
            else:
                assert physical == 0
            if new & 3:
                offset = (new & 0x00ffe008)*2
                plane, half = divmod(offset,16384)
                target, field = divmod(plane,11)
                assert field == (b[-1] >> (4*((new>>2)&1))) & 15
                assert (logical(target)*11+field)*16384+half == (word & 0x00ffe008)*2
                jobs.add((new&3,offset))
        assert cursor == (128 if block>=8 else 0)
    assert (len(jobs), carriers, flipped) == (5632,4096,2048)
    print("Column jobs, carries, wrong physical flip witnesses", len(jobs), carriers, flipped)


def check_mutations(data):
    for bit in (2, 3, 4, 13, 24):
        image = rows(data[ROTATED])
        x = next(word for word in image[8][:-1] if (word&3) and (word>>24) < 128)
        damaged = _replace_once(data[ROTATED], image, x, x^(1<<bit))
        try:
            verify_table({TABLE:data[TABLE], ROTATED:damaged})
        except AssertionError:
            continue
        raise AssertionError(f"missed modified bit {bit}")


def _replace_once(text, image, old, new):
    row = image[8]
    changed = row.copy()
    changed[row.index(old)] = new
    return _replace(text, "{"+", ".join(map(str,row))+"}", "{"+", ".join(map(str,changed))+"}")


def check_endpoints(folder, data):
    """Compile the actual entry, carry and exit address expressions on the CPU."""
    columns = data[COLUMN]
    begin = columns.index("const int logical = blockIdx.x/2;")
    end = columns.index("const Bank* table = roots+field;", begin)
    entry = columns[begin:end]
    ring = data[RING]
    start = ring.index("const int index = row*pitch+t*width+col;")
    carry = ring[start:ring.index("const auto x = direct::recover",start)]
    flip = re.search(r"const int flip = (.*?);",ring)[1]
    src = """
#include "gfn_discovery_direct_exit.cuh"
#include <cassert>
#include <cstdio>
using direct_exit::U;

template<bool Inverse, bool Rotated>
void check(U* work) {
    constexpr int pitch=4096, fields=11, plane=16384, width=32, size=1<<21;
    using Exit = direct_exit::Layout<size,pitch,Rotated>;
    int mismatch=0;
    for (int i=0; i<size; ++i) {
        const int row=i/pitch, t=i%pitch/width, col=i%width;
        const int physical = Rotated ? (t>>3) | ((t&7)<<4) : t;
        const int scaled = physical*16;
        const int start=physical*fields*plane+row*width+col;
        assert(Exit::source(i)==U(start));
        mismatch += Exit::source(i)!=direct_exit::Layout<>::source(i);
        @CARRY@
        assert(index==i && current==work+start);
        assert((@FLIP@)==(t%2));
        for (int field=0; field<fields; ++field) {
            const int expected=start+field*plane;
            // Unfold either outer/16 or lane/16 as the row within each register.
            const int lane=(row%32)*16+col%16, outer=lane;
            struct { int x; } blockIdx{2*t+col/16};
            @ENTRY@
            const int group=row/32;
            assert(inside+group*32*width==expected);
            const int ext=outside+group*32*(Inverse ? width : pitch);
            assert(ext==(Inverse ? expected : field*size+i));
        }
    }
    assert(mismatch==(Rotated ? 126*plane : 0));
    for (int row=0; row<512; ++row)
        for (int col=0; col<2; ++col) {
            const U i=(U(row*pitch)-2+col)&(size-1);
            const U loc=(U(row*width)-2+col)&(plane-1);
            assert(Exit::source(i)==127*fields*plane+loc);
        }
}

int main() {
    U* work = new U[11*(1<<21)];
    check<false,false>(work);
    check<true,false>(work);
    check<false,true>(work);
    check<true,true>(work);
    delete[] work;
    std::puts("All endpoint and carry addresses passed, including wrapped seeds");
}
"""
    src = src.replace("@ENTRY@", entry).replace("@CARRY@", carry).replace("@FLIP@", flip)
    (folder/"addresses.cpp").write_text(src)
    run(["/usr/bin/clang++","-std=c++17","-O2","-I.", "addresses.cpp","-o","addresses"],
        check=True, cwd=folder, timeout=20)
    run([folder/"addresses"], check=True, cwd=folder, timeout=15)


def audit(folder, *, with_archive=False):
    """Dry-run actual CUDA host launches. Check both units' device code with Clang."""
    runtime = sdk.RUNTIME+sdk.WARP+sdk.EXTRA+sdk.SHUFFLE+sdk.HOST+DECLARATIONS+FUNNEL
    (folder/"cuda_runtime.h").write_text(runtime)
    (folder/"cooperative_groups.h").write_text(sdk.STUB)
    (folder/"sys").mkdir()
    (folder/"sys/random.h").write_text("#pragma once\n")
    flags = [sdk.CLANG,"-std=c++17","-I.","-x","cuda","--cuda-gpu-arch=sm_75","-nocudainc","-nocudalib"]
    extra = ["-isystem","/opt/homebrew/include"]
    profiles = {}
    for unit in (UNIT, LINK):
        run([*flags, *extra, "-fsyntax-only", unit], cwd=folder, check=True, timeout=30)
        for key, body, ops in kernel_bodies(folder, f"#include <{unit}>\n", *extra):
            assert key not in profiles
            profiles[key] = body,ops
    for name in ("both","grouped","rotated"):
        symbol = SYMBOLS["B"].replace("4both", f"{len(name)}{name}")
        body, ops = profiles[symbol]
        assert ops["bar.sync"] == ops["bar.warp.sync"] == 2
        digest = sha256(body.encode()).hexdigest()
        if name == "both":
            assert digest == "a19f0fbe2bffb71de6336730eb94f7d626be1aebe4245b1bb1787a2e7530f8c5"
        print(name, ops.total(), digest)
    for factor in (1,3):
        for rotated in (0,1):
            prefix = f"_ZN8resident8pipelineILi{factor}ELb{rotated}EEE"
            (body,ops), = [p for k,p in profiles.items() if k.startswith(prefix)]
            assert ops["bar.sync"] == ops["ld.const.b32"] == 2
            assert body.count("barrier.sync 1, 512;")==2 and body.count("barrier.sync 2, 512;")==1
            assert ops["ld.global.b8"]==4 and ops["st.global.b8"]==1
            print("Resident", factor, rotated, ops.total())
    if with_archive:
        for factor in (1,3):
            prefix = f"_ZN8resident8archivedILi{factor}EEE"
            (body,ops), = [p for k,p in profiles.items() if k.startswith(prefix)]
            assert ops.total() == 2590 and ops["bar.sync"] == ops["ld.const.b32"] == 2
            assert body.count("barrier.sync 1, 512;")==2 and body.count("barrier.sync 2, 512;")==1
    assert len(profiles) == (36 if with_archive else 34)
    print("Device entries", len(profiles))
    host = [*flags, "--cuda-host-only", "-c"]
    run([*host, LINK], cwd=folder, check=True, timeout=30)
    bits = exponent(plan().radix).digits(2)[1:]
    for arm in ("both","archive" if with_archive else "grouped","rotated"):
        trace = recorder((1584,))
        if arm == "archive":
            trace = trace.replace("both_segment","archive_segment").replace("column_entry::s","column_entry::a")
        elif arm != "both":
            trace = specialize(trace,arm)
        (folder/"trace.cu").write_text(trace)
        run([*host,"trace.cu"], cwd=folder, check=True, timeout=30)
        run(["/usr/bin/clang++","trace.o",Path(LINK).stem+".o","-o","trace"],
            cwd=folder, check=True, timeout=30)
        print("Recording",arm)
        run([folder/"trace"], cwd=folder, input=bits, text=True, check=True, timeout=20)


def main():
    if not __debug__:
        raise RuntimeError("Enable source and address checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--stage", type=Path, help="stage verified CUDA inputs in a new directory")
    cli.add_argument("--unscaled", action="store_true", help="retain the archived control's carry instructions")
    args = cli.parse_args()
    data = sources(scaled=not args.unscaled)
    print("Generated archive", manifest(data))
    check_addresses()
    verify_table(data)
    check_mutations(data)
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for name, source in data.items():
            (folder/name).write_text(source)
        check_endpoints(folder, data)
        audit(folder)
    if args.stage:
        args.stage.mkdir()
        for name, source in data.items():
            (args.stage/name).write_text(source)


if __name__ == "__main__":
    main()
