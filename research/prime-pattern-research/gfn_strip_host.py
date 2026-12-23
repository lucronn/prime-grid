"""Replay the scaled six-field split and sequential four-tile carry on one CPU."""

from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from gfn_boundary_host import section
from gfn_compact_host import ARCHIVE, HERE
from gfn_strip_sources import scaled_source
from gfn_tail_host import FIELDS


PROGRAM = r"""
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include "quartet_radix.h"
#include "gfn_boundary.cuh"
#include "gfn_scaled_digit.cuh"
#define __device__
#define __forceinline__ inline
using U = uint32_t;
using W = uint64_t;
using S = int32_t;
using I = int64_t;
using Z = __int128;
inline U __umulhi(U x,U y) { return U(W(x)*y >> 32); }
#if defined(DENSE_SQUARE)
#include "full_transform.h"
#else
namespace transform { constexpr U size = 1u<<22; }
#endif
namespace transform { constexpr U fields = 6; }
namespace quartet_lazy {
CARRY_TYPES
SCALED_SPLIT
}

// Emulate all upward shuffles in lane order. Call index distinguishes
// iterations of the unrolled loop for the same physical lane.
U active_lane, calls, syncs;
I history[24][32];
template<class T>
T __shfl_up_sync(U mask, T x, U delta, U width) {
    assert(mask == 0xffffffffu && (width == 2 || width == 8) && calls < 24);
    I* slot = history[calls++];
    slot[active_lane%32] = x;
    return active_lane%width < delta ? x : T(slot[active_lane%32-delta]);
}
void __syncwarp(U mask) { assert(mask == 0xffffffffu); ++syncs; }

namespace gfn_strip {
INDEXING
REGISTER_SPLIT
}
using namespace gfn_strip;
static_assert(quartet_lazy::threads == 256 && scratch_words+halo_words == 6656);
constexpr Z base = Z(quartet_radix::D)<<53;
constexpr Z unit = Z(1)<<53;
uint8_t parity[size];
uint8_t visited[size];
U negative = 0, over_half = 0, rejected = 0;
U halo[halo_words];

struct Terms { Z u, v; S w; };
Z center(Z value) {
    value %= base;
    if (value >= base/2) value -= base;
    if (value < -base/2) value += base;
    return value;
}

#if defined(DENSE_SQUARE)
#include "closed_form.h"
#else
// These are synthetic inverse coefficients, not primality labels.
// Choose the low parity from a real length-2^22 square's diagonal law.
Terms coefficient(U pos) {
    const W a = W(pos+51)*0x9e3779b97f4a7c15ULL;
    const W b = W(pos+31)*0xd1b54a32d192ed03ULL;
    const U bit = pos&1 ? 0 : parity[pos/2]^parity[pos/2+size/2];
    const Z u = Z(a%quartet_radix::D)*unit + ((b>>11)&~W(1)) + bit - base/2;
    const Z v = Z(b%quartet_radix::D)*unit + (a>>11) - base/2;
    const S w = S((a^b)%2097151)-1048575;
    return {u,v,w};
}
#endif
Terms scaled(U pos, U multiplier) {
    auto [a,b,c] = coefficient(pos);
    a *= multiplier;
    b = b*multiplier+(a-center(a))/base;
    return {center(a),center(b),S(c*int(multiplier)+(b-center(b))/base)};
}
Z expected(U pos, U multiplier) {
    const auto now = scaled(pos,multiplier);
    const auto prev = scaled((pos+size-1)%size,multiplier);
    const auto older = scaled((pos+size-2)%size,multiplier);
    const Z pair = now.u + (pos ? prev.v : -prev.v);
    const Z prior = prev.u + (pos == 1 ? -older.v : older.v);
    const Z correction = (prior-center(prior))/base;
    return center(pair) + (pos < 2 ? -older.w : older.w) + (pos ? correction : -correction);
}

template<U q, U inverse>
U residue(const Terms& t,U pos) {
    // Horner form keeps all intermediates in signed 128-bit range.
    Z y = (t.w*base+t.v)%q;
    y = (y*base+t.u)%q;
    const U reduced = U((y+q)%q);
    return U(W(reduced)*inverse%q) + ((pos^q^(q>>23))&1)*q;
}
void supply(Values& values,U i,U pos) {
    const auto c = coefficient(pos);
    over_half += c.w > 800000 || c.w < -800000;
    FIELD_INPUTS
#if defined(DENSE_SQUARE)
    for (U field=0; field<6; ++field) {
        const U actual = transformed[field*size+pos];
        const U q = lazy::primes[field];
        assert(actual < 2*q && actual%q == values.field[field][i]%q);
        values.field[field][i] = actual;
    }
#endif
}
template<U q>
void verify_output(Digit digit, Z value) {
    const U y = gfn_scaled_digit::encode<q,53>(digit.low,digit.high);
    assert(y < 2*q && (W(y)<<32)%q == (value%q+q)%q);
}

template<U Multiplier>
void strip(U block) {
    const U first = block*strip_tiles*8;
    const U prefix = (first+pitch-2)%pitch;
    for (U lane=0; lane<512; ++lane) {
        active_lane = lane;
        calls = 0;
        Values v;
        if (lane < 128) {
            for (U i=0; i<8; ++i) {
                const U pos = (i*64+lane/2)*8192+prefix+lane%2;
                assert(location<2>(prefix,lane,i) == pos);
                supply(v,i,pos);
            }
        }
        start_strip<Multiplier>(v,parity,halo,prefix,lane);
        assert(calls == (lane < 128 ? 24 : 0));
    }
    for (U col=first; col<first+strip_tiles*8; col+=8) {
        for (U i=0; i<8; ++i) {
            for (U lane=0; lane<512; ++lane) {
                active_lane = lane;
                const U pos = (i*64+lane/8)*8192+col+lane%8;
                assert(location<8>(col,lane,i) == pos && !visited[pos]);
                visited[pos] = 1;
                Values v;
                supply(v,i,pos);
                const auto parts = split_at<Multiplier>(v,i,parity,pos);
                const auto target = scaled(pos,Multiplier);
                assert(parts.first.low+unit*parts.first.high == target.u);
                assert(parts.second.low+unit*parts.second.high == target.v);
                assert(parts.third == target.w);
                const Z value = expected(pos,Multiplier);
                negative += value < 0;
                const auto check = [&]() {
                    calls = syncs = 0;
                    Digit out = carry_digit(parts,pos,halo);
                    assert(calls == 5 && syncs == 1);
                    return out;
                };
                if (lane < 2 && i == 0 && block == 0) {
                    U& word = halo[(4-lane)*height];
                    word ^= 1;
                    const Digit bad = check();
                    assert(bad.low+unit*bad.high != value);
                    word ^= 1;
                    ++rejected;
                }
                const Digit digit = check();
                assert(digit.low+unit*digit.high == value);
                assert((U(digit.low)&1) == (U(value)&1));
                FIELD_OUTPUTS
            }
        }
    }
}
int main() {
#if defined(DENSE_SQUARE)
    dense_square();
    for (U block=0; block<pitch/(8*strip_tiles); ++block) strip<3>(block);
    assert(negative == size/2);
#else
    for (U i=0; i<size; ++i) parity[i] = (W(i+1)*0xfed145b378bc3211ULL)>>63;
    for (U block=0; block<pitch/(8*strip_tiles); ++block) {
        if (block&1) strip<1>(block);
        else strip<3>(block);
    }
#endif
    assert(std::count(visited,visited+size,1) == size);
    assert(rejected == 2*strip_tiles && over_half && negative);
    std::printf("D %u interior %u halo %u encodings %u negative %u large thirds %u rejected %u\n",
                quartet_radix::D,size,size/(4*strip_tiles),6*size,negative,over_half,rejected);
}
"""


def program():
    carry = (ARCHIVE/"quartet_lazy_carry.cuh").read_text()
    generated = scaled_source(carry)
    strip = (HERE/"gfn_strip.cuh").read_text()
    kernel = section(strip, "void __launch_bounds__(512) boundary", "template<bool ScaledInput")
    assert kernel.index("start_strip<") < kernel.index("__syncthreads();") < kernel.index("invert<8>")
    assert strip.index("__syncwarp(full_mask)") < strip.index("if (column == 7) publish")
    sources = {
        "CARRY_TYPES": section(carry, "using U = uint32_t;", "// B=D*2^53."),
        "SCALED_SPLIT": section(generated, "template<U a>", "template<U a, bool ScaledInput"),
        "INDEXING": section(strip, "using U = uint32_t;", "// At each sample boundary"),
        "REGISTER_SPLIT": (section(strip, "struct Values", "template<int Width>\n__device__ __forceinline__ void invert")
                           + section(strip, "template<U Multiplier>\n__device__ __forceinline__ quartet_lazy::Split",
                                     "template<U Field>")),
        "FIELD_INPUTS": "\n".join(
            f"    values.field[{j}][i] = residue<{q},{pow(2048 << 64, -1, q)}>(c,pos);"
            for j, (q, _) in enumerate(FIELDS)),
        "FIELD_OUTPUTS": "\n".join(f"                verify_output<{q}>(digit,value);" for q, _ in FIELDS),
    }
    code = PROGRAM
    for key, value in sources.items():
        assert code.count(key) == 1
        code = code.replace(key, value)
    return code


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    code = program()
    with TemporaryDirectory() as folder:
        exe = Path(folder)/"strip"
        for odd in (90_999_989, 77_137_957):
            subprocess.run(["clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
                            "-fsanitize=undefined", "-fno-sanitize-recover=undefined",
                            "-I", str(ARCHIVE), "-I", str(HERE), f"-DQUARTET_ODD={odd}",
                            "-x", "c++", "-", "-o", exe], input=code, text=True, check=True)
            subprocess.run([exe], check=True)
