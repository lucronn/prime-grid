"""Test rolling quotient registers and interleaved emission on the midpoint ring."""

from collections import Counter
from pathlib import Path
import re
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_five_sources import _replace
from gfn_midpoint_t4 import configuration
from gfn_ring_arithmetic import EXTRA, RUNTIME, SHUFFLE, STUB, UNIT, WARP, kernel_bodies
from gfn_ring_banks import wavefronts


KERNEL = "gfn_short_ring_kernel.cuh"
BULK = """
    const auto z = short_carry::quotient<true,A>(x,prev,index,short_carry::midpoint(draws,index));
    Quotient previous;
    #pragma unroll
    for (int j=0; j<fields; ++j) {
        const S selected = col == 31 ? edge.z[j] : z.z[j];
        previous.z[j] = __shfl_sync(0xffffffffu,selected,(col+31)&31);
        edge.z[j] = z.z[j];
    }
    short_carry::emit_at<A>(x,z,previous,current,plane,index,local);"""

STREAM = """
    constexpr auto p = short_carry::parameters<A>();
    const S v = index ? prev.hi : -prev.hi;
    const I scaled = I(v)*I(p.scale);
    const U draw = short_carry::midpoint(draws,index);
    const I high = short_carry::dot<true>(x.t,p.frac_hi,x.common)+(scaled>>17)+(I(draw)<<14);
    const I low = short_carry::dot<true>(x.t,p.frac_lo,x.common);
    const I small = (high+(low>>24))>>30;
    #pragma unroll
    for (int j=0; j<fields; ++j) {
        const I value = short_carry::dot<true>(x.t,p.matrix[j],x.common)+small;
        const S z = short_carry::montgomery(value,p.q[j],p.recenter[j]);
        const S selected = col == 31 ? edge.z[j] : z;
        const S previous = __shfl_sync(0xffffffffu,selected,(col+31)&31);
        edge.z[j] = z;
        const I digit = I(x.t[j])*p.raw[j]+I(z)*p.cancel[j]+(index ? previous : -previous);
        current[j*plane+local] = U(short_carry::montgomery(digit,p.q[j],false));
    }"""


def generate(source, stream, reset=True):
    start = source.index("// Positions 0..511")
    end = source.index("struct CarryStorage", start)
    source = source[:start]+"// Only the initial row records cross warps.\n"+source[end:]
    source = _replace(source, "entries = threads+2*warps", "entries = warps")
    source = _replace(source, "sizeof(CarryStorage) == 24128", "sizeof(CarryStorage) == 896")
    source = _replace(source, "const int edge = threads+warps+lane/2;", "const int edge = lane/2;")
    source = _replace(source, "CarryStorage& a, int first_row, int t, S& edge_slope)",
                      "int first_row, int t, S& edge_slope, Quotient& edge)")
    start = source.index("    const int edge = threads+")
    end = source.index("    Lift x;", start)
    source = source[:start]+source[end:]
    start = source.index("\n    const auto z", source.index("void advance("))
    source = source[:start]+(STREAM if stream else BULK)+source[source.index("\n}", start):]
    source = _replace(source, "    S edge_slope = 0;", "    S edge_slope = 0;\n    Quotient edge{};")
    if reset:
        source = _replace(source, "            const bool invert", """            edge_slope = 0;
            edge = {};
            const bool invert""")
    source = _replace(source, "                edge_slope = a.carry.hi[width+threadIdx.x/width];",
                      """                const int warp = threadIdx.x/width;
                edge_slope = a.carry.hi[width+warp];
                #pragma unroll
                for (int j=0; j<fields; ++j) edge.z[j] = a.carry.words[j][warp];""")
    return _replace(source, "draws,a.carry,first_row,t,edge_slope);",
                    "draws,first_row,t,edge_slope,edge);")


PREAMBLE = r"""
#include <gfn_short_carry.cuh>
#include <cassert>
#include <cstdio>
#include <random>
#include <vector>
#define __device__
#define __forceinline__ inline
namespace sc = short_carry;
struct { unsigned x; } threadIdx;
static unsigned calls, barriers, logical;
static int records[2048][12];
void __syncwarp(unsigned mask) {assert(mask==~0u);}
void __syncthreads() {++barriers;}
int __shfl_sync(unsigned mask, int sent, int src) {
    assert(mask==~0u && src==int((logical+31)&31) && calls<12);
    const auto from = (logical%32==31 ? logical-32 : logical)&2047;
    assert(sent==records[from][calls]);
    return records[(logical-1)&2047][calls++];
}
namespace test {
using U = uint32_t;
using S = int32_t;
using I = int64_t;
using sc::Lift;
using sc::Quotient;
using sc::Slope;
constexpr int threads = 512, fields = 11, width = 32, pitch = 128, rows = 16;
constexpr int tiles = pitch/width, length = rows*pitch, plane = rows*width, warps = 16;
"""

HOST = r"""
template<int A>
void verify(std::mt19937& random) {
    constexpr auto p = sc::parameters<A>();
    std::vector<U> work(length*fields);
    std::vector<U> current(plane*fields);
    std::vector<uint16_t> seeds(length);
    for (int j=0; j<fields; ++j)
        for (int i=0; i<length; ++i) {
            U word = random()%p.q[j];
            if (word && (random()&1)) word -= p.q[j];
            work[j*length+i] = word;
        }
    for (auto& seed : seeds) seed = uint16_t(random());
    std::vector<Lift> x(length);
    std::vector<Slope> s(length);
    std::vector<Quotient> z(length);
    for (int i=0; i<length; ++i) {
        s[i] = sc::lift<true,A>(work.data(),nullptr,length,i,x[i]);
        records[i][0] = s[i].hi;
    }
    for (int i=0; i<length; ++i) {
        z[i] = sc::quotient<true,A>(x[i],s[(i+length-1)%length],i,sc::midpoint(seeds.data(),i));
        for (int j=0; j<fields; ++j) records[i][j+1] = z[i].z[j];
    }
    CarryStorage shared{};
    barriers = 0;
    for (threadIdx.x=0; threadIdx.x<threads; ++threadIdx.x)
        initialize<A>(work.data(),seeds.data(),shared,0);
    assert(barriers==threads);
    S slopes[threads];
    Quotient edges[threads];
    for (int lane=0; lane<threads; ++lane) {
        slopes[lane]=shared.hi[width+lane/width];
        for (int j=0; j<fields; ++j) edges[lane].z[j]=shared.words[j][lane/width];
    }
    for (int t=0; t<tiles; ++t) {
        std::vector<U> expected(plane*fields);
        for (int pos=0; pos<plane; ++pos) {
            const int i=pos/width*pitch+t*width+pos%width;
            for (int j=0; j<fields; ++j)
                current[j*plane+pos] = t==tiles-1 ? 0xffffffffu : work[j*length+i];
            sc::emit_at<A>(x[i],z[i],z[(i+length-1)%length],expected.data(),plane,i,pos);
        }
        for (int pos=0; pos<plane; ++pos) {
            const int lane = (pos*113+t*39)%threads;
            threadIdx.x=lane;
            logical=lane/width*pitch+t*width+lane%width;
            calls=0;
            advance<A>(work.data(),current.data(),seeds.data(),0,t,slopes[lane],edges[lane]);
            assert(calls==12);
        }
        assert(expected==current && barriers==threads);
    }
}
} // namespace test
int main() {
    std::mt19937 rng(20261221);
    test::verify<1>(rng);
    test::verify<3>(rng);
    std::puts("Generated lane body matched 45056 field outputs and 49152 sends.");
}
"""


def host(folder, source):
    start = source.index("struct CarryStorage")
    stop = source.index("template<int A>\n__global__", start)
    path = folder/"lane.cpp"
    path.write_text(PREAMBLE+source[start:stop]+HOST)
    binary = folder/"lane"
    run(["clang++", "-std=c++17", "-O1", "-Wall", "-Wextra", "-Werror",
         "-fsanitize=undefined", "-fno-sanitize-recover=all", "-I", folder,
         path, "-o", binary], check=True, timeout=20)
    run([binary], check=True, timeout=10)


def live_counts(body):
    """Backward PTX register demand. Count b64 twice and exclude predicates."""
    registers = re.compile(r"%r(?:d|s)?\d+")
    ops, labels = [], {}
    for line in body.splitlines():
        line = line.partition("//")[0].strip()
        if line.endswith(":"):
            labels[line[:-1]] = len(ops)
        if not line or line.startswith(".") or not line.endswith(";"):
            continue
        predicated = line.startswith("@")
        if predicated:
            line = line.split(maxsplit=1)[1]
        token = line[:-1].split(maxsplit=1)
        op = token[0]
        args = token[1] if len(token)>1 else ""
        dest = set()
        if not predicated and not op.startswith(("st.", "bra", "ret", "bar.")):
            i = args.index("}")+1 if args.startswith("{") else args.index(",")
            dest.update(registers.findall(args[:i]))
            args = args[i:]
        reads = set(registers.findall(args))
        ops.append((op, reads, dest, args, predicated))

    live = [set() for _ in ops]+[set()]
    changed = True
    while changed:
        changed = False
        for i in reversed(range(len(ops))):
            op, reads, dest, args, predicated = ops[i]
            if op.startswith("bra"):
                after = live[labels[args]]
                if predicated:
                    after = after | live[i+1]
            else:
                after = live[i+1] if op!="ret" else set()
            new = reads | (after-dest)
            if new != live[i]:
                live[i] = new
                changed = True
    start = next(i for i, item in enumerate(ops) if item[0]=="shfl.sync.idx.b32")
    left = max(i for i in labels.values() if i<=start)
    right = next(i for i in range(start, len(ops)) if ops[i][0].startswith("bra"))
    assert not live[0]

    def weight(words):
        return sum(2 if word.startswith("%rd") else 1 for word in words)

    regular = Counter(ops[i][0] for i in range(left, right))
    peak = max(map(weight, live[left:right+1]))
    through = set.intersection(*live[left:right+1])
    emitted = [op for op, *_ in ops[left:right] if op in ("shfl.sync.idx.b32", "st.global.b32")]
    pending = emitted.index("st.global.b32")-1
    return regular, (peak, weight(through), peak-weight(through), pending)


def sensitivity():
    # Count scalar shared requests using each lane's old address and exact bank index.
    pair = 0
    for t in range(2):
        for warp in range(16):
            edge = 512+16*t+warp
            middle = list(range(32*warp, 32*warp+31))
            pair += wavefronts(middle+[edge], 1)+wavefronts([edge ^ 16]+middle, 1)
    old = 11*pair*32*64
    shuffles = 11*128*32*16
    assert (old, shuffles)==(2838528, 720896)
    for mhz in (450, 705, 735):
        # 40 SMs. One wavefront, 16 lanes of shuffle or 64 lanes of select per cycle.
        cycles = old-2*shuffles-shuffles//2
        barrier = 128*32*512//16
        print("MHz and modeled microseconds: raw shared, after exchange, with barrier",
              mhz, *(round(x/(40*mhz), 6) for x in (old, cycles, cycles+barrier)))


def main():
    sensitivity()
    trial = configuration("four")
    data = trial.payload()
    source = data[KERNEL]
    variants = {"control": source, "bulk": generate(source, False),
                "stream": generate(source, True), "retained": generate(source, True, False)}
    with TemporaryDirectory() as temp:
        folder = Path(temp)
        for name, body in data.items():
            if name.endswith((".cuh", ".h")):
                (folder/name).write_text(body)
        host(folder, variants["stream"])
        (folder/"cuda_runtime.h").write_text(RUNTIME+WARP+EXTRA+SHUFFLE)
        (folder/"cooperative_groups.h").write_text(STUB)
        flags = [flag for flag in trial.build("g++-13", False) if flag.startswith("-D")]
        units = []
        for key, source in variants.items():
            name = key+".cuh"
            (folder/name).write_text(source.replace("namespace short_ring", "namespace "+key))
            units.append(UNIT.replace("gfn_ring_kernel.cuh", name).replace("ring::", key+"::"))
        seen = set()
        for name, body, ops in kernel_bodies(folder, "\n".join(units), *flags):
            if "pipelineILi" not in name:
                continue
            key = next(k for k in variants if k+"8pipeline" in name)
            a = int(name.split("ILi")[1][0])
            seen.add((key, a))
            regular, peaks = live_counts(body)
            print(key, a, "static and regular", sum(ops.values()), sum(regular.values()),
                  "barriers", ops["bar.sync"], "indexed", regular["shfl.sync.idx.b32"],
                  "regular peak / throughout / difference / shuffles before first emit", peaks)
            assert regular["st.global.b32"]==11 and ops["bar.warp.sync"]==1
            if key != "control":
                assert ops["bar.sync"]==5 and regular["shfl.sync.idx.b32"]==12
                assert not any("shared" in op or "bar." in op for op in regular)
            else:
                assert ops["bar.sync"]==6 and regular["shfl.sync.idx.b32"]==1
                assert regular["ld.shared.b32"]==regular["st.shared.b32"]==11
        assert seen == {(k, a) for k in variants for a in (1, 3)}


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all arithmetic checks")
    main()
