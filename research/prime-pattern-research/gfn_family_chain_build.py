"""Generate a lane-local fourth-power candidate from the pinned paired timing sources."""

from pathlib import Path

import gfn_family_chain_slots as slots
import gfn_family_join_balance as paired
from gfn_dither_device import initializer
from gfn_five_sources import _replace


DEVICE = Path(__file__).with_name("gfn_family_chain.cuh")
MIDDLE = Path(__file__).with_name("gfn_family_chain_middle.cuh")
TABLE = "40145397982fb4e3c744c1ed9254d2ef9beb6307770a874c2d0725efb81737d5"
ORIGINAL = "fabe4022ee648ededd7a7a02b7c5eb1a6e8dfa77d2d3a3d06ea46f103b804f9f"


def chain_math(direct):
    # Halving i moves bit zero of the owner to the highest tile bit.
    # The two parity partners then differ by 8,192 in the same tile.
    body = _replace(direct,
                    "result.beta = (index&1)&(parity[index/2]^parity[index/2+(1u<<20)]);",
                    """const U half = ((index>>1)&~8192u) | ((index&1u)<<20);
    result.beta = ((index>>14)&1)&(parity[half]^parity[half+8192]);""")
    return (body+DEVICE.read_text()).replace("namespace direct", "namespace chain_direct").replace(
        "direct::", "chain_direct::")


def pipeline(source):
    old, new = slots.build(source)
    plain = slots.rows(source.split("static constexpr U dispatch_words", 1)[1])[:40]
    assert slots.digest((plain, new)) == TABLE
    source = _replace(source, initializer(map(initializer, old)), initializer(map(initializer, new)))
    start = source.index("namespace direct {")
    end = source.index("#undef DIRECT_STEP", start)
    source = source[:start]+chain_math(source[start:end])+source[end:]
    source = source.replace("namespace ring", "namespace balance").replace("ring::", "balance::")
    for scalar in (1, 3):
        source = source.replace(f"Kernel s{scalar}()", f"Kernel j{scalar}()")
    # The original storage declaration stays to preserve the bank offsets.
    start = source.index("RING_STEP void put(")
    end = source.index("using pair_transform::Bank;", start)
    source = source[:start]+"#if defined(__CUDACC__) || defined(__CUDA__)\n"+source[end:]
    source = source.replace("using direct::", "using chain_direct::")
    source = _replace(source, "S edge_slope = 0;", "chain::History history{};")
    start = source.index("            if (t<tiles) {")
    end = source.index("\n            }", start)+len("\n            }")
    source = source[:start]+"""            if (t<130) {
                const U owner = (id-8)*threads+(lane-threads);
                chain::step<A>(work,draws,parity,next,owner,t,history);
            }"""+source[end:]
    # The old low digit was lane&7. The new low digit is constant in
    # each column task. Since 11*3 = 1 mod 8 we need only its low bits.
    source = _replace(source, "U action; // zero idle, one forward, two inverse",
                      "U action, wing;")
    source = _replace(source, "return {work+offset,roots+((word>>2)&1u),word&3u};",
                      """const U wing = 3*((word>>13)-(word>>4))&7u;
    return {work+offset,roots+((word>>2)&1u),word&3u,wing};""")
    source = _replace(source, "const Roots* table, S q, S* scratch, int lane",
                      "const Roots* table, S q, S* scratch, int lane, int wing")
    assert source.count("job.bank,q,shared,lane);") == 2
    source = source.replace("job.bank,q,shared,lane);", "job.bank,q,shared,lane,job.wing);")
    front = source.index("void column_phase(")
    tail = source.index("#if !defined(COLUMN_KERNELS)", front)
    columns = source[front:tail]
    assert columns.count("(lane&7)") == 2
    return source[:front]+columns.replace("(lane&7)", "wing")+source[tail:]


def header(source):
    """The original boundary kernels bracket one complete transposed span."""
    layout = DEVICE.read_text().split("struct History")[0]+"} // namespace chain\n"
    source = _replace(source, "#undef DIRECT_STEP", layout+"#undef DIRECT_STEP")
    middle = source.index("__global__ void __launch_bounds__(256,3) middle(")
    source = source[:middle]+MIDDLE.read_text()+"\n"+source[middle:]
    marker = "    verify(kernels::middle, 256, 3, 0);"
    source = _replace(source, marker, marker+"""
    verify(kernels::chain_middle, 256, 3, 0);
    verify(kernels::chain_move, 256, 1, 0);""")
    start = source.index("inline void balanced(")
    end = source.index("inline void advance(", start)
    return source[:start]+"""inline void balanced(Buffers& engine, const unsigned* multipliers, int count,
                     uint16_t* samples, uint8_t* current, uint8_t* spare) {
    const dim3 columns(256, pair_transform::fields);
    const dim3 rows(512, pair_transform::fields);
    const dim3 copies(pair_transform::size/256, pair_transform::fields);
    kernels::columns<false><<<columns,512>>>(engine.work,engine.input,engine.roots);
    checked(cudaGetLastError());
    // Once opened, the initial canonical buffer is free as a resident image.
    kernels::chain_move<<<copies,256>>>(engine.work,engine.input,samples,engine.draws,
                                       current,engine.parity,true);
    checked(cudaGetLastError());
    void* args[] = {&engine.input, &engine.roots, &samples, &current, &spare};
    for (int i=0; i<count; ++i) {
        kernels::chain_middle<<<rows,256>>>(engine.input,engine.roots);
        checked(cudaGetLastError());
        if (i+1<count) {
            const auto kernel = multipliers[i]==3 ? column_entry::j3() : column_entry::j1();
            checked(cudaLaunchCooperativeKernel(reinterpret_cast<const void*>(kernel),
                    ring::blocks, ring::block_threads, args, ring::shared_bytes, nullptr));
            std::swap(current,spare);
        } else {
            kernels::chain_move<<<copies,256>>>(engine.work,engine.input,samples,engine.draws,
                                               current,engine.parity,false);
            checked(cudaGetLastError());
            kernels::columns<true><<<columns,512>>>(engine.work,engine.work,engine.roots);
            checked(cudaGetLastError());
            if (multipliers[i] == 3)
                direct_exit::carry<3><<<direct_exit::blocks, direct_exit::threads>>>(
                    engine.work, engine.draws, engine.input, engine.parity, engine.next);
            else
                direct_exit::carry<1><<<direct_exit::blocks, direct_exit::threads>>>(
                    engine.work, engine.draws, engine.input, engine.parity, engine.next);
            checked(cudaGetLastError());
        }
        std::swap(engine.parity,engine.next);
    }
}

"""+source[end:]


def verifier(source):
    # Column barrier 1 and the full-block barrier remain. The lane-local
    # history has no 512-thread seed barrier. Inspect the new main kernels too.
    source = _replace(source, paired.TABLE, TABLE)
    source = _replace(source, "    if pipeline:\n        maximum, shared",
                      """    if role == "move":
        maximum, shared = 128, 0
    elif pipeline:
        maximum, shared""")
    source = _replace(source, "    pattern = (rf", """    barriers = 3 if pipeline else 1
    if pipeline and "7balance" in kernel["symbol"]:
        barriers = 2
    if role == "move":
        barriers = 0
    pattern = (rf""")
    source = _replace(source, "{3 if pipeline else 1}", "{barriers}")
    source = _replace(source, "    owners = {}", """    expected["J.middle"] = expected["B.middle"]
    expected["J.move"] = b""
    owners = {}""")
    source = _replace(source, '== 16, "duplicate kernel body"', '== 18, "duplicate kernel body"')
    return source+"""
PREFIXES["J.middle"] = "_ZN8proposal14pair_transform6detail12chain_middleE"
PREFIXES["J.move"] = "_ZN8proposal14pair_transform6detail10chain_moveE"
"""


def build(data):
    from gfn_discovery_match_t4 import manifest

    assert manifest(data) == ORIGINAL
    data[paired.UNIT] = pipeline(data["proposal.cu"])
    data["fourth.h"] = header(data["fourth.h"])
    data[paired.prior.ELF] = verifier(data[paired.prior.ELF])
    arm = _replace(data[paired.ARM], "    Buffer<Bank> banks{11};",
                   """    Buffer<Bank> banks{11};
    Buffer<uint16_t> samples{n};
    Buffer<uint8_t> current{n}, spare{n};""")
    data[paired.ARM] = _replace(arm, "segment::balanced(live,factors,count,true);",
                               "segment::balanced(live,factors,count,samples.ptr,current.ptr,spare.ptr);")
    return data


def host_check(source, folder):
    from subprocess import run

    original = source[source.index("namespace direct {"):source.index("#undef DIRECT_STEP")]
    test = Path(__file__).with_name("gfn_family_chain_host.cpp").read_text()
    headers = "#include <cstdint>\n#include <cstdio>\n#include <cstdlib>\n#define DIRECT_STEP inline\n"
    cpp = folder/"chain.cpp"
    cpp.write_text(headers+original+chain_math(original)+test)
    run(["clang++", "-std=c++17", "-Wall", "-Wextra", "-Werror", "-O3",
         "-fsanitize=undefined", "-fno-sanitize-recover=all", cpp, "-o", "chain"],
        cwd=folder, check=True, timeout=45)
    run([folder/"chain"], cwd=folder, check=True, timeout=45)
