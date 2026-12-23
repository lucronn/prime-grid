"""Check and count 16-word wide-field tiles for the fixed fourth-power repacking."""

from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

import gfn_discovery_wide_grid as grid
from gfn_dither_columns_ptx import ROOT, RUNTIME, kernel_bodies
from gfn_five_sources import _replace
from gfn_warp_floor import PRODUCTS, rounded
from structure import progression_primes


FUSED = r"""
// Let h = high(x, floor(2^32 w/q)). Then 0 <= xw - hq < 2q < 2^32.
// Both low-word operations may wrap; their combined residue is exact.
PAIR_INLINE U fused_times(U x, uint2 w, U negative_q) {
    const U h = dither_transform::detail::high(x,w.y);
#if defined(__CUDA_ARCH__)
    U low, value;
    asm("mul.lo.u32 %0, %1, %2;" : "=r"(low) : "r"(x), "r"(w.x));
    asm("mad.lo.u32 %0, %1, %2, %3;" : "=r"(value) : "r"(h), "r"(negative_q), "r"(low));
    return value;
#else
    return x*w.x + h*negative_q;
#endif
}

template<bool Inverse>
PAIR_INLINE void fused_pair(U& a, U& b, uint2 w, U q, U negative_q) {
    using dither_transform::detail::reduce;
    const U x = reduce(a,q);
    if constexpr (Inverse) {
        const U y = reduce(b,q);
        a = x+y;
        b = fused_times(y+q-x,w,negative_q);
    } else {
        const U y = reduce(fused_times(b,w,negative_q),q);
        a = x+y;
        b = x+q-y;
    }
}
"""


def wide_tiles():
    """Reuse the original register accesses in both host and PTX translations."""
    for inverse in (False, True):
        for levels in range(1, 5):
            original = grid.tile("wide", inverse, levels)
            yield original
            fused = _replace(original, "void wide_", "void fused_")
            fused = _replace(fused, "U x[16];", "const U negative_q = 0u-q;\n    U x[16];")
            # Aggregating via assignment makes Clang narrow one word from a
            # 64-bit register. Read the members of the same table separately.
            for slot in range(1, 1 << levels):
                root = f"table[{slot}]"
                fused = _replace(fused, f" = {root};", f" = {{{root}.x,{root}.y}};")
            call = "dither_transform::detail::butterfly<true,"
            assert fused.count(call) == fused.count(",q);") == 8*levels
            yield fused.replace(call, "fused_pair<").replace(",q);", ",q,negative_q);")


HOST = r"""
#include "gfn_dither_transform.cuh"
#include <array>
#include <cassert>
#include <cstdio>
#include <random>
using namespace dither_transform;
#define PAIR_INLINE inline
#define __global__
"""


CHECKS = r"""
using Words = std::array<U,16>;
using Tile = void (*)(U*, const U*, const uint2*, U);
constexpr Tile tiles[2][2][4] = TILES;

int reverse_bits(int x, int bits) {
    int y = 0;
    for (int i=0; i<bits; ++i) y = 2*y+((x>>i)&1);
    return y;
}

// The partial levels evaluate stride independent polynomials at the odd
// powers of a primitive 2n-th root. Inverse uses the unnormalized transpose
// at reciprocal points, independently of the butterfly implementation.
Words direct(const Words& x, U root, U q, int levels, bool inverse) {
    const int n = 1<<levels, stride = 16/n;
    Words out{};
    for (int k=0; k<n; ++k) {
        const U exponent = stride*(2*reverse_bits(k,levels)+1);
        const U point = detail::power(root,inverse ? 32-exponent : exponent,q);
        W factor = 1;
        for (int j=0; j<n; ++j) {
            for (int i=0; i<stride; ++i) {
                const int a = (inverse ? j : k)*stride+i;
                const int b = (inverse ? k : j)*stride+i;
                out[a] = U((out[a]+factor*x[b])%q);
            }
            factor = factor*point%q;
        }
    }
    return out;
}

int main() {
    std::mt19937 rng(2026122321);
    int checked[2]{}, roundtrips = 0, failures[2][2]{};
    for (U q : std::vector<U>FIELDS) {
        U root = 1;
        for (U i=2; detail::power(root,16,q)!=q-1; ++i)
            root = detail::power(i,(q-1)/32,q);
        // Supply -1/w in the inverse slot, matching the reflected table
        // order in dither_transform::detail::run. Each root has two words.
        uint2 table[2][16]{};
        for (int depth=0; depth<4; ++depth) {
            const int width = 1<<depth;
            for (int i=0; i<width; ++i) {
                const U w = detail::power(root,(2*reverse_bits(i,depth)+1)<<(3-depth),q);
                table[0][width+i] = table[1][2*width-1-i] = {w,U((W(w)<<32)/q)};
            }
        }
        for (int levels=1; levels<=4; ++levels) {
            const U edges[] = {0,1,q/2,q-1,q,q+1,2*q-2,2*q-1};
            for (int sample=0; sample<64; ++sample) {
                Words x;
                for (int i=0; i<16; ++i)
                    x[i] = sample<8 ? edges[(i+sample)%8] : rng()%(2*q);
                Words expected[2] = {direct(x,root,q,levels,false),direct(x,root,q,levels,true)};
                for (int inverse=0; inverse<2; ++inverse) {
                    const auto baseline = tiles[0][inverse][levels-1];
                    const auto fused = tiles[1][inverse][levels-1];
                    Words old, result;
                    baseline(old.data(),x.data(),table[inverse],q);
                    fused(result.data(),x.data(),table[inverse],q);
                    assert(old==result);
                    for (int i=0; i<16; ++i) {
                        assert(result[i]<2*q && result[i]%q==expected[inverse][i]);
                        ++checked[inverse];
                    }
                    if (!inverse) {
                        Words back;
                        tiles[1][1][levels-1](back.data(),result.data(),table[1],q);
                        for (int i=0; i<16; ++i) {
                            assert(back[i]<2*q && back[i]%q==(W(x[i])<<levels)%q);
                            ++roundtrips;
                        }
                    }
                    // Repeating edge vectors can null the final inverse
                    // difference. Exercise each damaged root on random inputs.
                    if (sample<8) continue;
                    const uint2 first = table[inverse][1];
                    const U neg = q-first.x;
                    for (int damage=0; damage<2; ++damage) {
                        table[inverse][1] = damage ? uint2{neg,U((W(neg)<<32)/q)} : uint2{first.x,0};
                        fused(result.data(),x.data(),table[inverse],q);
                        int mismatches = 0;
                        for (int i=0; i<16; ++i)
                            mismatches += result[i]%q!=expected[inverse][i];
                        assert(mismatches>0);
                        failures[inverse][damage] += mismatches;
                    }
                    table[inverse][1] = first;
                }
            }
        }
    }
    assert(checked[0]==21*4*64*16 && checked[1]==checked[0] && roundtrips==checked[0]);
    std::printf("Forward, inverse, round-trip positions %d %d %d\n",checked[0],checked[1],roundtrips);
    std::printf("Quotient/sign mismatches forward %d %d inverse %d %d\n",
                failures[0][0],failures[0][1],failures[1][0],failures[1][1]);
}
"""


def check(folder, tiles):
    fields = progression_primes(1 << 18, (1 << 31)-1)[-21:]
    assert len(fields) == 21 and min(fields)>1 << 30
    print("Field count, smallest, largest", len(fields), fields[0], fields[-1])
    names = []
    for variant in ("wide", "fused"):
        directions = []
        for inverse in (0, 1):
            functions = [f"{variant}_{inverse}_{levels}" for levels in range(1, 5)]
            directions.append("{"+",".join(functions)+"}")
        names.append("{"+",".join(directions)+"}")
    harness = _replace(CHECKS, "TILES", "{"+",".join(names)+"}")
    harness = _replace(harness, "FIELDS", "{"+",".join(map(str,fields))+"}")
    binary = folder/"repack"
    run(["clang++", "-std=c++17", "-O2", "-fsanitize=undefined", "-fno-sanitize-recover=all",
         "-I", ROOT, "-x", "c++", "-", "-o", binary], input=HOST+FUSED+tiles+harness,
        text=True, check=True, timeout=30)
    run([binary], check=True, timeout=15)


def compile_tiles(folder, tiles):
    runtime = _replace(RUNTIME, "return ((uint64_t)x*y)>>32;",
                       'unsigned z; asm("mul.hi.u32 %0, %1, %2;" : "=r"(z) : "r"(x), "r"(y)); return z;')
    (folder/"cuda_runtime.h").write_text(runtime)
    (folder/rounded.ARITHMETIC).write_text(rounded.arithmetic())
    source = """#include <cuda_runtime.h>
#include <gfn_oriented.cuh>
#include <gfn_dither_transform.cuh>
using namespace oriented;
#define PAIR_INLINE __device__ __forceinline__
""" + PRODUCTS + FUSED + tiles
    source += "\n".join(grid.tile(v,inv,level) for v in ("cheap","full")
                        for inv in (False,True) for level in range(1,5))
    rows = {}
    for name, _, counts in kernel_bodies(folder, source):
        if name.startswith("_ZN16dither_transform"):
            continue
        variant, inverse, levels = name.split("_")
        levels = int(levels)
        loads = 16+2*((1<<levels)-1)
        assert counts["ld.global.b32"] == loads and counts["st.global.b32"] == 16
        ops = {op: n for op,n in counts.items() if not op.startswith(("ld.","st.","ret","cvta."))}
        assert not any(op.startswith(("bra","mov.")) for op in ops)
        low = sum(n for op,n in ops.items() if op.startswith(("mul.lo.","mad.lo.")))
        high = sum(n for op,n in ops.items() if op.startswith(("mul.hi.","mad.hi.")))
        assert high == 8*levels and not counts["mul.lo.s64"]
        conversions = counts["cvt.u32.u64"]
        assert conversions == ((1<<levels)-1 if variant=="wide" else 0)
        if variant=="fused":
            assert counts["mad.lo.u32"] == 8*levels and counts["neg.s32"] == 1
        rows[variant,int(inverse),levels] = (sum(ops.values()),low,high,conversions,counts["neg.s32"])
    return rows


def report(rows):
    assert len(rows)==32
    for inverse in (0,1):
        for depth in range(1,5):
            assert rows["fused",inverse,depth][0] < rows["wide",inverse,depth][0]
    print("All arithmetic incl. conversions and prep, low, high, root conversions, negations")
    for variant in ("wide","fused","cheap","full"):
        for inverse in (0,1):
            print(variant, "inverse" if inverse else "forward",
                  *(rows[variant,inverse,depth] for depth in range(1,5)))
        for stages, fields, length in ((17,21,1<<20),(18,11,1<<21)):
            blocks, tail = divmod(stages,4)
            result = tuple(fields*(length//16)*sum(
                blocks*rows[variant,i,4][metric]+rows[variant,i,tail][metric] for i in (0,1))
                for metric in range(5))
            print(variant, stages, "stages", fields, "fields", result)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    with TemporaryDirectory() as tmp:
        tiles = "\n".join(wide_tiles())
        check(Path(tmp),tiles)
        report(compile_tiles(Path(tmp),tiles))
