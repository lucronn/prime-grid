"""Stage the 26-code peer arm alongside the actual staged B prime-test worker."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

import gfn_discovery_shift_launch as sdk
from gfn_carry_center_ptx import INTRINSICS
from gfn_discovery_match_preflight import DECLARATIONS
from gfn_discovery_match_t4 import PREPARE, manifest
from gfn_discovery_mont_pair import FUNNEL
from gfn_dither_device import initializer
from gfn_family_column_middle_confirm import Trial
from gfn_family_ordinal_link import DISPATCH, LINK, ORIGINAL, TABLE, UNIT, rows
from gfn_family_peer import BLOCKS, decode, plans
from gfn_family_peer_device import HANDOFF, HELPERS, RESET
from gfn_family_spacing_launch import exponent, plan, recorder
from gfn_five_sources import _replace


ENTRY = "gfn_family_column_link.cuh"
PACKED = "gfn_family_peer.inc"
SEGMENT = "gfn_peer_segment.cuh"


def add_pipeline(data, blocks, fenced):
    """Slot zero was unused in the timed module. Warm-up uses its own module."""
    data[PACKED] = initializer(initializer(row) for row in blocks)
    code = _replace(data[DISPATCH], "gfn_aligned_octet_dispatch.inc", PACKED)
    marker = "template<int A>\n__global__ void __launch_bounds__(block_threads,1) pipeline("
    start = code.index(marker)
    code = code[:start]+code[code.index("#endif", start):]
    start = code.index(marker)
    end = code.index("#endif", start)
    original = code[start:end]
    peer = _replace(original, " pipeline(", " peer(")
    peer = _replace(peer, "uint8_t* next) {", "uint8_t* next, U* progress) {")
    peer = _replace(peer, "    S edge_slope = 0;", RESET+"    S edge_slope = 0;")
    cut = "        if (epoch) grid.sync();\n        const U word = dispatch_words[1][id][epoch];"
    peer = _replace(peer, cut, HANDOFF)
    peer = _replace(peer, "dispatch_words[1][id][epochs]", "dispatch_words[0][id][epochs]")
    peer = _replace(peer, "dispatch_words[id]", "dispatch_words[0][id]")
    peer = _replace(peer, "dispatch_words[key]", "dispatch_words[0][key]")
    assert peer.count("dispatch_words[0]") == 3 and peer.count("grid.sync();") == 1
    assert peer.endswith(original.split(cut)[1])
    helpers = HELPERS.split("template<int Count")[0].replace("PAIR_INLINE", "OCTET_INLINE")
    if fenced:
        helpers = _replace(helpers, "ld.acquire.gpu.global.u32", "ld.relaxed.gpu.global.u32")
        poll = "while (observe(progress+peer) < U(epoch)) {}"
        peer = _replace(peer, poll, poll+'\n                        asm volatile("fence.acq_rel.gpu;" ::: "memory");')
    data[DISPATCH] = code[:end]+helpers+peer+code[end:]
    data[ENTRY] = _replace(data[ENTRY], "Kernel k1();\nKernel k3();", """
using Peer = void (*)(unsigned*, const folded_transform::Bank*, const uint16_t*,
                      const uint8_t*, uint8_t*, unsigned*);
Peer p1();
Peer p3();""")
    for factor in (1, 3):
        data[LINK] = _replace(data[LINK], f"Kernel k{factor}() {{ return folded_ring::pipeline<{factor}>;",
                              f"Peer p{factor}() {{ return resident::peer<{factor}>;")


def specialize(text):
    return text.replace("both_segment", "peer_segment").replace("column_entry::s", "column_entry::p")


def launchers(data):
    segment = specialize(data["gfn_both_segment.cuh"])
    assert segment.count("column_entry::p") == 4
    segment = _replace(segment, "    uint8_t* next;", """    uint8_t* next;
    unsigned* progress;
    size_t progress_words;""")
    segment = _replace(segment, "    const Region buffers[] = {", """    if (engine.progress_words < folded_ring::blocks ||
        reinterpret_cast<uintptr_t>(engine.progress) % 32)
        throw std::invalid_argument("invalid progress buffer");
    const Region buffers[] = {
        region(engine.progress, folded_ring::blocks),""")
    data[SEGMENT] = _replace(segment, "&engine.next};", "&engine.next, &engine.progress};")

    # Give the aligned tail of work exactly the same lifetime as the work allocation.
    data[PREPARE] = _replace(data[PREPARE], "    work = allocate<U>(words);", """
    static_assert(words == 11*(1<<21) && sizeof(U)==4);
    work = allocate<U>(words+40);
    check(cudaMemset(work+words,255,40*sizeof(U)));""")
    body = _replace(data[UNIT], "gfn_negate_segment.cuh", SEGMENT)
    body = body.replace("negate_segment::", "peer_segment::").replace("'N'", "'P'")
    start = body.index("constexpr char order")
    stop = body.index("constexpr int threes", start)
    body = body[:start]+body[start:stop].replace("N", "P")+body[stop:]
    start = body.index("peer_segment::Buffers{")
    stop = body.index("break;", start)
    args = _replace(body[start:stop], "arms[1].next}", "arms[1].next,work+words,40}")
    body = body[:start]+args+body[stop:]
    body = _replace(body, "peer_segment::resources,folded_transform::roots,\n"
                    "                         column_entry::s1(),column_entry::s3()",
                    "peer_segment::resources,folded_transform::roots,\n"
                    "                         column_entry::p1(),column_entry::p3()")
    assert body.count("column_lift::record(") == 3 and body.count("comparison.verify(reference);") == 1
    data[UNIT] = _replace(body, "PASS STAGED MIDDLE", "PASS PEER SQUARE")
    del data["gfn_negate_segment.cuh"]


def sources(fenced=False):
    with redirect_stdout(None):
        public = Trial.payload()
        mapped, _, _, waits, blocks = plans()
    data = {name: body for name, body in public.items() if name.endswith((".cu", ".cuh", ".h", ".inc"))}
    assert manifest(data) == ORIGINAL
    assert list(map(list, zip(*rows(data[TABLE]), strict=True))) == mapped
    assert BLOCKS == 40
    add_pipeline(data, blocks, fenced)
    launchers(data)
    assert decode(rows(data[PACKED]), mapped) == waits
    return data


CONTROLS = r"""
    short_grid = true;
    reject(resources);
    short_grid = false;
    resources();
    unsigned pair[] = {1, 3};
    auto bad = [&](uintptr_t address, size_t length) {
        auto damaged = image;
        damaged.progress = reinterpret_cast<unsigned*>(address);
        damaged.progress_words = length;
        reject([&] { advance(damaged,pair,2,true); });
        assert(trace.empty() && !transitions);
    };
    bad(0,40);
    bad(tail,39);
    bad(tail+4,40);
    bad(UINTPTR_MAX-31,40);
    for (uintptr_t first : {uintptr_t(0x10000000), uintptr_t(0x20000000), uintptr_t(0x30000000),
                            uintptr_t(0x40000000), page, page+digits}) {
        bad(first,40);
        bad(first-128,40);
    }
    bad(tail-32,40);
    assert(rejected==18 && trace.empty());
    fail_cooperative = true;
    reject([&] { advance(image,pair,2,true); });
    fail_cooperative = false;
    assert(trace=="FM" && !transitions && image.parity==planes[0] && image.next==planes[1]);
    trace.clear();
    std::printf("Peer rejected controls %d\n",rejected);
    rejected = 0;
"""


def peer_trace():
    source = specialize(recorder((1584,)))
    source = _replace(source, "Buffers image{", """
constexpr uintptr_t tail = 0x20000000u + sizeof(unsigned)*folded_transform::words;
Buffers image{""")
    source = _replace(source, "planes[0], planes[1]};",
                      "planes[0], planes[1], reinterpret_cast<unsigned*>(tail), 40};")
    source = _replace(source, "    if (fail_cooperative) return 1;", """
    assert(*static_cast<unsigned**>(a[5]) == reinterpret_cast<unsigned*>(tail));
    if (fail_cooperative) return 1;""")
    return _replace(source, "    resources();", CONTROLS)


def check_host(data):
    """Compile the complete witness worker and record both compared host paths."""
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for name, text in data.items():
            (folder/name).write_text(text)
        runtime = sdk.RUNTIME+sdk.WARP+sdk.EXTRA+sdk.SHUFFLE+sdk.HOST+DECLARATIONS+FUNNEL+INTRINSICS
        (folder/"cuda_runtime.h").write_text(runtime)
        (folder/"cooperative_groups.h").write_text(sdk.STUB)
        (folder/"sys").mkdir()
        (folder/"sys/random.h").write_text("#pragma once\n")
        flags = [sdk.CLANG, "-std=c++17", "-I.", "-x", "cuda", "--cuda-gpu-arch=sm_75",
                 "-nocudainc", "-nocudalib", "-isystem", "/opt/homebrew/include"]
        for unit in (UNIT, LINK):
            run([*flags, "-fsyntax-only", unit], cwd=folder, check=True, timeout=30)
        host = [*flags, "--cuda-host-only", "-c"]
        run([*host, LINK], cwd=folder, check=True, timeout=30)
        bits = exponent(plan().radix).digits(2)[1:]
        for arm, trace in (("B", recorder((1584,))), ("P", peer_trace())):
            (folder/"trace.cu").write_text(trace)
            run([*host, "trace.cu"], cwd=folder, check=True, timeout=30)
            run(["/usr/bin/clang++", "trace.o", Path(LINK).stem+".o", "-o", "trace"],
                cwd=folder, check=True, timeout=30)
            print("Host recorder", arm, flush=True)
            run([folder/"trace"], cwd=folder, input=bits, text=True, check=True, timeout=20)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable worker checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--stage", type=Path)
    cli.add_argument("--fenced", action="store_true")
    args = cli.parse_args()
    data = sources(args.fenced)
    print("Worker files, manifest", len(data), manifest(data))
    check_host(data)
    if args.stage:
        args.stage.mkdir()
        for name, content in data.items():
            (args.stage/name).write_text(content)
