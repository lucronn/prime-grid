"""Host replay of the signed 32-bit shuffle with paired, on-demand midpoint draws."""

from collections import Counter
from dataclasses import replace
from io import BytesIO
from pathlib import Path
from random import Random
from struct import pack
from subprocess import PIPE, run
from tempfile import TemporaryDirectory

from flint import ctx

import gfn_midpoint_chain as midpoint
import gfn_midpoint_t4 as device
import gfn_projection_chain as chain
import gfn_ring_arithmetic as arithmetic
from gfn_five_sources import _replace


DRAWS = r"""
struct Draws {
    std::vector<uint16_t> raw;
    U count;
    bool packed;
    Draws(U n, bool half):raw(half ? n/2 : n),count(n),packed(half) {}
    U size() const { return count; }
    uint16_t operator[](U i) const {
        assert(i<count);
        if (!packed) return raw[i];
        U seed = raw[i%(count/2)];
        if (i>=count/2) seed = ((seed&255u)<<8)|(seed>>8);
        const U address = i<count/2 ? i : short_carry::size/2 + (i-count/2);
        const uint16_t draw = short_carry::midpoint(raw.data(),address);
        assert(draw==(seed&65528u)+4);
        return draw;
    }
};

void check_addresses() {
    constexpr U n = 1u<<21;
    Draws draws(n,true);
    assert(draws.raw.size()*sizeof(uint16_t)==2u*1024*1024);
    for (U i=0; i<n/2; ++i)
        draws.raw[i] = uint16_t(i+(i>>16)*997);
    size_t missed_swap = 0;
    for (U i=0; i<n; ++i) {
        const U j = i&(n/2-1);
        const uint16_t seed = uint16_t(j+(j>>16)*997);
        const U selected = i<n/2 ? seed : __builtin_bswap16(seed);
        const U correct = selected/8*8+4;
        assert(draws[i]==correct);
        missed_swap += correct!=U(seed)/8*8+4;
    }
    assert(missed_swap==16u*(65536-256));
}
"""


SHUFFLED = r"""
// An independent enumeration of the warp communication. The physical row
// is shortened to 64 positions to include cross-row and cross-tile edges.
template<int A>
Image shuffled(const Image& square, const Draws& draws) {
    namespace sc = short_carry;
    const U n = draws.size();
    const U width = n==32 ? 32 : 64;
    Image result(square.size());
    for (U row=0; row<n; row+=width) {
        const U end = (row+n-1)%n;
        sc::Lift prior{}, last{};
        const auto before = sc::lift<true,A>(square.data(),nullptr,n,end-1,prior);
        auto retained = sc::lift<true,A>(square.data(),nullptr,n,end,last);
        auto incoming = sc::quotient<true,A>(last,before,end,draws[end]);
        for (U start=row; start<row+width; start+=32) {
            sc::Lift lifts[32];
            sc::Slope send[32];
            sc::Quotient z[32];
            for (U col=0; col<32; ++col) {
                const auto own = sc::lift<true,A>(square.data(),nullptr,n,start+col,lifts[col]);
                send[col] = col==31 ? retained : own;
                if (col==31) retained=own;
            }
            for (U col=0; col<32; ++col) {
                const U i=start+col;
                z[col]=sc::quotient<true,A>(lifts[col],send[(col+31)%32],i,draws[i]);
            }
            for (U col=0; col<32; ++col) {
                const auto& prev = col ? z[col-1] : incoming;
                sc::emit_at<A>(lifts[col],z[col],prev,result.data(),n,start+col,start+col);
            }
            incoming=z[31];
        }
    }
    return result;
}
"""


def fixture():
    source = (chain.ROOT/"gfn_projection_chain.cpp").read_text()
    source = _replace(source, "using Draws = std::vector<uint16_t>;", DRAWS)
    source = _replace(source, "Draws draws(n);", "Draws draws(n,(flags&1)!=0);")
    source = _replace(source, "read(draws);", "read(draws.raw);")
    source = _replace(source, "nullptr,draws.data(),result.data()", "nullptr,draws,result.data()")
    source = _replace(source, "(flags&1) && i+1<count", "(flags&1) != 0")
    source = _replace(source, "int main() {", "int main() {\n    check_addresses();")
    source = _replace(source, "template<int A>\nImage step", SHUFFLED+"\ntemplate<int A>\nImage step")
    source = _replace(source, """    if (compact)
        return carry<short_carry::Lift>(square,draws,short_carry::lift<true,A>,
                                        short_carry::quotient<true,A>,short_carry::emit_at<A>);""",
                      """    if (compact) {
        const Image halo=carry<short_carry::Lift>(square,draws,short_carry::lift<true,A>,
                        short_carry::quotient<true,A>,short_carry::emit_at<A>);
        const Image warp=shuffled<A>(square,draws);
        assert(halo==warp);
        return warp;
    }""")
    return _replace(source, "        if (i==0 && (flags&8)) {",
                    "        assert(stage<n>(state,false));\n        if (i==0 && (flags&8)) {")


def device_headers(point):
    shift, d, _ = chain.CASES[point]
    local = chain.configuration(point).payload()
    arithmetic.stage(local, d, shift)
    data = device.configuration(point).payload()
    for path in (arithmetic.PLAN, "gfn_oct_carry.cuh", "gfn_oct_plan.h",
                 "gfn_pair_export.cuh", "gfn_pair_refresh.cuh"):
        assert data[path] == local[path], path

    kernel = local[arithmetic.KERNEL].replace("namespace ring", "namespace short_ring")
    assert kernel.count("draws[index]") == 2
    kernel = kernel.replace("draws[index]", "short_carry::midpoint(draws,index)")
    assert data["gfn_short_ring_kernel.cuh"] == kernel
    header = data[arithmetic.CARRY]
    assert header.count("midpoint(draws,i)") == 1
    step = "DITHER_STEP S high(S x, S y)"
    tail = "#if defined(__CUDACC__)"
    def definitions(text):
        start = text.index(step)
        return text[start:text.index(tail, start)]
    assert definitions(local[arithmetic.CARRY]) == definitions(header)
    exit_launch = data["gfn_short_ring_segment.cuh"]
    assert "short_carry::launch<true>" in exit_launch and "oct_carry::launch" not in exit_launch
    return data


def compile_driver(folder, point):
    shift, d, _ = chain.CASES[point]
    data = device_headers(point)
    # Keep the launch-independent refresh code and substitute the indexed
    # table view for its raw pointer on both paths.
    name = "gfn_pair_refresh.cuh"
    header = _replace(data[name], "template<U N>\nDITHER_REFRESH_INLINE void refresh_lane",
                      "template<U N, class Table>\nDITHER_REFRESH_INLINE void refresh_lane")
    data[name] = _replace(header, "const uint16_t* draws, U* output, uint8_t* next, U block",
                          "const Table& draws, U* output, uint8_t* next, U block")
    for filename, text in data.items():
        if filename.endswith((".cuh", ".h")):
            (folder/filename).write_text(text)
    source = folder/"shuffle.cpp"
    binary = folder/"shuffle"
    source.write_text(fixture())
    run(["clang++", "-std=c++17", "-O1", "-Wall", "-Wextra", "-Werror",
         "-fsanitize=undefined", "-fno-sanitize-recover=all", f"-DPACKED_D={d}ULL",
         f"-DGFN_BASE_SHIFT={shift}", "-I", folder, source, "-o", binary],
        check=True, timeout=35)
    return binary


def panel(binary, c, samples, rng, fresh):
    assert midpoint.risk(13, True, midpoint.Q//(c*c))[1] < midpoint.ball(midpoint.SPAN_RISK)
    states = [[chain.image(case.digits)]*2 for case in samples]
    counts = Counter()
    for stage in range(max(len(case.slices) for case in samples)):
        data = bytearray()
        jobs = []
        for case, images in zip(samples, states, strict=True):
            if stage >= len(case.slices):
                continue
            n = len(case.draws)
            seeds = ([rng.randrange(1 << 16) for _ in range(n//2)]
                     if fresh or stage else case.draws[:n//2])
            draws = midpoint.table(seeds+[0]*(n//2), 13, True)
            sequence = case.slices[stage]
            for arm, (image, words) in enumerate(zip(images, (draws, seeds), strict=True)):
                flags = 2+4*case.negative+arm
                data.extend(bytes((n.bit_length()-1, len(sequence), flags)))
                data.extend(image)
                data.extend(pack(f"<{len(words)}H", *words))
                data.extend(sequence)
            jobs.append((images, draws, sequence))
        result = run([binary], input=data, stdout=PIPE, timeout=20, check=True)
        reply = BytesIO(result.stdout)
        for images, draws, sequence in jobs:
            midpoint.verify(reply, c, sequence, images, draws, counts)
            counts["singletons"] += len(sequence) == 1
            counts["field words"] += 11*len(draws)*len(sequence)
        assert not reply.read()
    assert counts["compact"] == counts["original"]
    print("Fresh initial draws", fresh, "inputs", len(samples), dict(counts))
    return counts


def check():
    original_rng = Random(20261221639)
    draw_rng = Random(20261221653)
    total = Counter()
    for point, (shift, odd, _) in chain.CASES.items():
        c = (odd << shift)**4
        cases = list(chain.cases(c, shift, original_rng))
        singleton = [replace(case, slices=((case.slices[0][0],), (3, 1)))
                     for case in cases if case.kind == "ties"]
        with TemporaryDirectory() as tmp:
            binary = compile_driver(Path(tmp), point)
            print("Point", point)
            for fresh in (False, True):
                total.update(panel(binary, c, cases+singleton, draw_rng, fresh))
    print("Total", dict(total))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all assertions")
    with ctx.workprec(192):
        check()
