"""Change signed field scales between the parity plan and the 15-bit carry."""

from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

import gfn_discovery_ordinary as ordinary
import gfn_discovery_parity_kernel as parity
from gfn_discovery_even_one import one_plan
from gfn_discovery_parity_check import N, R, center
from gfn_discovery_parity_dense import constants
from gfn_discovery_parity_schedule import witness
from gfn_dither_device import initializer


def weights(source, target):
    rows = []
    for old, new in zip(source.fields, target.fields, strict=True):
        q, _, _, scale = old
        assert q == new[0] and q < R//2
        gain = new[-1]*pow(scale, -1, q) % q
        weight = center(R*gain, q)
        folded = weight*pow(q, -1, R) % R
        assert (weight*scale-R*new[-1]) % q == 0 and folded*q % R == weight % R
        rows.append(initializer([q, q//2, weight, f"{folded}u"]))
    assert len(rows) == 11
    return "{\n        "+",\n        ".join(rows)+"\n    }"


def header(p):
    """Generate gfn_even_scale.cuh for the original plan p."""
    short = one_plan(p, bits=15)
    assert N == 8192*256 and R == 1 << 32
    return f"""#pragma once
#include <cuda_runtime.h>

namespace even_scale {{
struct alignas(16) Scale {{
    int q, half, weight;
    unsigned folded;
}};
static __device__ __constant__ Scale table[2][11] = {{
    {weights(p, short)},
    {weights(short, p)}
}};

// Launch <<<dim3(8192,11),256>>>. Preserve the separate parity plane.
// Discard the image if any lane sets the range alarm.
template<bool ToShort>
__global__ void convert(unsigned* image, unsigned* alarm) {{
    const unsigned j = blockIdx.y;
    const unsigned i = j*(1u<<21)+blockIdx.x*256u+threadIdx.x;
    const Scale s = table[ToShort ? 0 : 1][j];
    const int x = int(image[i]);
    if (x <= -s.q || x >= s.q) {{
        atomicOr(alarm,1u);
        return;
    }}
    // x*weight and low*q have identical low words. Their high-word
    // difference is the exact quotient by 2^32, with magnitude
    // below q/2 + q^2/2^33 < q. One signed correction centers it.
    const int low = int(unsigned(x)*s.folded);
    int y = __mulhi(x,s.weight)-__mulhi(low,s.q);
    if (y > s.half) y -= s.q;
    if (y < -s.half) y += s.q;
    image[i] = unsigned(y);
}}
}} // namespace even_scale
"""


def native(p, name):
    """Use the same per-plan scale and witness arrays as the native trials."""
    if p.d == 484:
        arrays = "using I = long long;\n"+constants(p)
        arrays += "constexpr auto& fields = prime;\nconstexpr auto& scales = scale;\n"
    else:
        arrays = ordinary.constants(p=p).removeprefix("#pragma once\n")
        arrays += "using namespace ordinary_constants;\n"
    words, bit = witness(p)
    return f"""namespace {name} {{
{arrays}
constexpr unsigned start[] = {initializer(words)};
constexpr unsigned parity = {bit};
}}
"""


HOST = """
#pragma once
#include <cstdint>
#define __global__
#define __device__
#define __constant__ constexpr
struct { unsigned x, y; } blockIdx, threadIdx;
int __mulhi(int x, int y) { return int((int64_t(x)*y)>>32); }
void atomicOr(unsigned* p, unsigned mask) { *p |= mask; }
"""


REPLAY = r"""
#include <gfn_even_scale.cuh>
#include <scales.hpp>
#include <cassert>
#include <climits>
#include <cstdio>
#include <vector>

constexpr unsigned n = 1u<<21;
static_assert(original::parity == trial::parity && original::parity == 1);

int centered(int64_t x, int q) {
    int r = int(x%q);
    if (r > q/2) r -= q;
    if (r < -q/2) r += q;
    return r;
}

template<bool forward>
void check(unsigned* image) {
    unsigned alarm = 0;
    unsigned aliases = 0;
    for (unsigned j=0; j<11; ++j) {
        const int q = original::fields[j];
        assert(q == int(trial::fields[j]));
        const int64_t src = forward ? original::scales[j] : trial::scales[j];
        const int seed = forward ? original::start[j] : trial::start[j];
        for (unsigned i=0; i<n; ++i) {
            const int digit = int(i*0x9e3779b9u);
            const int x = centered(i==n-1 ? seed : digit*src, q);
            auto& word = image[j*n+i];
            if (!forward) assert(int(word)==x);
            int alias = x;
            if ((i&1) && x) {
                alias += x<0 ? q : -q;
                ++aliases;
            }
            word = unsigned(alias);
        }
    }
    // Run the actual kernel body over every launch coordinate before checking
    // the planes, so a wrong stride cannot hide behind immediate readback.
    for (blockIdx.y=0; blockIdx.y<11; ++blockIdx.y)
        for (blockIdx.x=0; blockIdx.x<8192; ++blockIdx.x)
            for (threadIdx.x=0; threadIdx.x<256; ++threadIdx.x)
                even_scale::convert<forward>(image,&alarm);
    assert(alarm==0);
    for (unsigned j=0; j<11; ++j) {
        const int q = original::fields[j];
        const int64_t dst = forward ? trial::scales[j] : original::scales[j];
        const int target = forward ? trial::start[j] : original::start[j];
        for (unsigned i=0; i<n; ++i) {
            const int digit = int(i*0x9e3779b9u);
            const int expected = centered(i==n-1 ? target : digit*dst,q);
            assert(int(image[j*n+i])==expected);
        }
    }
    std::printf("forward %d, words %u, noncentral inputs %u\n",forward,11*n,aliases);
}

template<bool forward>
void edges(unsigned* image) {
    blockIdx.x = 0;
    threadIdx.x = 0;
    for (unsigned j=0; j<11; ++j) {
        blockIdx.y = j;
        const int q = original::fields[j];
        auto& word = image[j*n];
        for (int x : {INT_MIN,-q,q,INT_MAX}) {
            unsigned alarm = 4;
            word = unsigned(x);
            even_scale::convert<forward>(image,&alarm);
            assert(alarm==5 && int(word)==x);
        }
        for (int x : {1,q-1,q/2,q/2+1}) {
            unsigned alarm = 0;
            word = unsigned(x);
            even_scale::convert<forward>(image,&alarm);
            const unsigned first = word;
            word = unsigned(x-q);
            even_scale::convert<forward>(image,&alarm);
            assert(word==first && int(word)>=-q/2 && int(word)<=q/2);
            even_scale::convert<!forward>(image,&alarm);
            assert(alarm==0 && int(word)==centered(x,q));
        }
    }
}

int main() {
    std::vector<unsigned> image(11*n);
    check<true>(image.data());
    check<false>(image.data());
    edges<true>(image.data());
    edges<false>(image.data());
}
"""


def check(p):
    from gfn_dither_columns_ptx import RUNTIME, kernels
    from gfn_pair_connected import COMPILER, EXTRA

    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        (folder/"gfn_even_scale.cuh").write_text(header(p))
        (folder/"cuda_runtime.h").write_text(HOST)
        arrays = native(p, "original")+native(one_plan(p, bits=15), "trial")
        (folder/"scales.hpp").write_text(arrays)
        binary = folder/"scale"
        print("Plan", p.d)
        run([*COMPILER, "-I", folder, "-x", "c++", "-", "-o", binary],
            input=REPLAY, text=True, check=True, timeout=30)
        run([binary], check=True, timeout=30)
        (folder/"cuda_runtime.h").write_text(RUNTIME+EXTRA)
        device = """#include <gfn_even_scale.cuh>
template __global__ void even_scale::convert<true>(unsigned*,unsigned*);
template __global__ void even_scale::convert<false>(unsigned*,unsigned*);
"""
        entries = list(kernels(folder, device))
        assert len(entries) == 2
        for name, ops in entries:
            assert ops["ld.global.b32"] == ops["st.global.b32"] == ops["atom.global.or.b32"] == 1
            assert not any(op.startswith(("div.", "rem.")) for op in ops)
            print("Clang PTX", name, sum(ops.values()), "sites")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all scale checks")
    check(parity.plan())
    check(ordinary.plan())
