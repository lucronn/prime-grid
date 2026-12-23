"""Replay the fused GFN boundary with host warp shuffles and exact signed digits."""

from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

from gfn_compact_host import ARCHIVE, HERE


PROGRAM = r"""
#include <algorithm>
#include <cassert>
#include <cstdio>
#include "gfn_boundary.cuh"
using namespace gfn_boundary;
using W = uint64_t;
using Wide = __int128;
using std::min;
constexpr I unit = I(1)<<53;
constexpr U tile = rows*width;
static_assert(length == (1u<<22) && rows == 1024 && columns == 4096);
static_assert(threads == 512 && width == 8 && tile == 8192);
struct { U x; } blockIdx, threadIdx;
struct uint2 { U x,y; };
inline uint2 make_uint2(U a,U b) { return {a,b}; }
inline U __umulhi(U a,U b) { return W(a)*b>>32; }
#define __device__
#define __forceinline__ inline

// Model the archived split's output, keyed by its physical input index.
// The first two wrap positions have deliberately different nonzero signs.
namespace quartet_radix { S D; }
using quartet_radix::D;
struct Parts { Digit first, second; S third; };
Parts parts(U pos) {
    const S half = D/2;
    if (pos == length-2) return {{0,0},{0,half},12};
    if (pos == length-1) return {{0,half},{0,half},-23};
    if (pos == 0) return {{0,-half},{0,0},0};
    if (pos == 1) return {};
    const W a = (W(pos)+13)*0x9e3779b97f4a7c15ULL;
    const W b = (W(pos)+17)*0xd1b54a32d192ed03ULL;
    return {{I(a>>11)-unit/2,S(U(b)%D)-half},
            {I(b>>11)-unit/2,S(U(a)%D)-half},S((a^b)>>39)-(1<<24)};
}

Wide value(Digit d) { return Wide(d.high)*unit+d.low; }
S correction(Wide x) {
    const Wide half = Wide(D)*unit/2;
    return (x>=half)-(x < -half);
}
Wide reference(U pos) {
    const Parts now = parts(pos), prev = parts((pos+length-1)%length);
    const Parts older = parts((pos+length-2)%length);
    const Wide current = value(now.first)+(pos ? 1 : -1)*value(prev.second);
    const Wide prior = value(prev.first)+(pos == 1 ? -1 : 1)*value(older.second);
    return current-Wide(correction(current))*D*unit
           +(pos < 2 ? -1 : 1)*older.third+(pos ? 1 : -1)*correction(prior);
}

// All shuffles go upward, so increasing lane order supplies every source.
// Each call site has a separate history for the current warp.
bool halo;
U split_count, shuffle_count;
I history[64][32];
template<class T>
T __shfl_up_sync(U mask, T input, U delta, U group) {
    const U lane = threadIdx.x%32;
    assert(mask == 0xffffffffu && group == (halo ? 2u : 8u));
    assert(delta == (!halo && shuffle_count%4 == 2 ? 2u : 1u));
    assert(shuffle_count < 64);
    I* data = history[shuffle_count++];
    data[lane] = input;
    return lane%group < delta ? input : T(data[lane-delta]);
}
namespace quartet_lazy {
template<U Multiplier>
Parts split(const U*,const uint8_t*,U pos) {
    const U lane = threadIdx.x, round = split_count++;
    const U row = halo ? round*256+lane/2 : round*64+lane/8;
    const U base = row*4096+blockIdx.x*8;
    assert(row < 1024 && base%8 == 0 && tile_position(blockIdx.x,row) == base);
    const U expected = halo ? (base+length-2+lane%2)%length : base+lane%8;
    assert(pos == expected);
    return parts(pos);
}
RESIDUE
}
namespace lazy {
constexpr U length = 1024;  // Only the first 1024 roots enter a column.
FIELDS
SHOUP
RUN
}

// Replay each lane through the first transpose, then the second, then
// both reads. Store independent snapshots at the two block barriers.
namespace transform {
SLOT
U stage, snapshot[2][tile];
template<int From,int To,int Width>
void reorder(U* x,U*,int lane) {
    constexpr U pass = From == 64 ? 0 : 1;
    for (int i=0; i<16; ++i) {
        if (pass == stage) snapshot[pass][slot<From,Width>(lane,i)] = x[i];
        if (pass < stage) x[i] = snapshot[pass][slot<To,Width>(lane,i)];
    }
}
}
struct Output {
    U field, words[tile];
    U& operator[](U index) {
        const U pos = index%length;
        assert(index/length == field && (pos%4096)/8 == blockIdx.x);
        return words[8*(pos/4096)+pos%8];
    }
};
namespace gfn_boundary {
DEVICE_HELPERS
template<U Multiplier>
Digits produce(const U* scratch,uint8_t* next) {
    const U* inverse = nullptr;
    const uint8_t* parity = nullptr;
    PACK_BODY
    return digits;
}
}

U scratch[tile];
uint8_t next_bit[length];
Digits lanes[threads];
Wide expected[tile];
uint2 table[6*1024];
U forward_count = 0, rejected = 0;
template<U Field>
void check_forward() {
    constexpr U q = lazy::primes[Field];
    auto* w = table+Field*1024;
    w[0] = lazy::Shoup::encode(1,q);
    for (U span=1; span<1024; span*=2) {
        W t = lazy::roots[Field];
        for (U i=span; i<(1u<<20); i*=2) t = t*t%q;
        for (U j=0; j<span; ++j) w[span+j] = lazy::Shoup::encode(w[j].x*t%q,q);
    }
    Output actual{Field,{}};
    for (transform::stage=0; transform::stage<3; ++transform::stage)
        for (threadIdx.x=0; threadIdx.x<threads; ++threadIdx.x)
            forward_field<Field>(lanes[threadIdx.x],actual,table,scratch);

    // Independent ten-level transform in increasing physical row order.
    U ref[tile];
    for (U i=0; i<tile; ++i) ref[i] = U((expected[i]%q+q)%q);
    for (U span=1; span<1024; span*=2) {
        const U half = tile/(2*span);
        for (U j=0; j<span; ++j) {
            for (U i=2*j*half; i<(2*j+1)*half; ++i) {
                const U a = ref[i], b = W(w[span+j].x)*ref[i+half]%q;
                ref[i] = (a+b)%q;
                ref[i+half] = (a+q-b)%q;
            }
        }
    }
    bool wrong_order = false;
    for (U lane=0; lane<threads; ++lane) {
        for (U i=0; i<16; ++i) {
            const U x = actual.words[512*i+lane];
            const U target = ref[(16*(lane/8)+i)*8+lane%8];
            assert(x < 4*q && x%q == target);
            wrong_order |= x%q != ref[512*i+lane];
            ++forward_count;
        }
    }
    assert(wrong_order);
    ++rejected;
}

bool matches(const Digits& d,U i,Wide x,U parity) {
    return d.lo[i] == U(x) && d.mid[i] == U(x>>32)
           && unpack_high(d.high[i/2],i) == S(x>>64) && parity == (U(x)&1);
}

template<U Multiplier>
void reject_faults() {
    assert(reference(0) == unit-13 && reference(1) == 22);
    assert(!matches(lanes[0],0,reference(0),next_bit[0]^1));
    Digits damaged = lanes[0];
    damaged.high[0] ^= 1;
    assert(!matches(damaged,0,reference(0),next_bit[0]));
    rejected += 2;
    // Flip each halo sign in shared memory, then corrupt lane two's
    // incoming third digit in the saved shuffle history of lane zero.
    for (U lane=0; lane<3; ++lane) {
        threadIdx.x = lane;
        split_count = shuffle_count = 0;
        if (lane < 2) {
            U& word = scratch[(4-lane)*rows];
            word = U(-S(word));
        } else {
            ++history[2][0];
        }
        const Digits wrong = produce<Multiplier>(scratch,next_bit);
        assert(!matches(wrong,0,reference(lane),next_bit[lane]));
        ++rejected;
    }
}

template<U Multiplier>
void check_block() {
    halo = true;
    for (threadIdx.x=0; threadIdx.x<threads; ++threadIdx.x) {
        split_count = shuffle_count = 0;
        prepare_halos<Multiplier>(nullptr,nullptr,scratch);
        assert(split_count == 4 && shuffle_count == 12);
    }
    halo = false;
    for (threadIdx.x=0; threadIdx.x<threads; ++threadIdx.x) {
        const U lane = threadIdx.x;
        split_count = shuffle_count = 0;
        lanes[lane] = produce<Multiplier>(scratch,next_bit);
        assert(split_count == 16 && shuffle_count == 64);
        for (U i=0; i<16; ++i) {
            const U pos = (64*i+lane/8)*4096+8*blockIdx.x+lane%8;
            const Wide x = reference(pos);
            expected[512*i+lane] = x;
            assert(matches(lanes[lane],i,x,next_bit[pos]));
        }
    }
    if (blockIdx.x == 0) reject_faults<Multiplier>();
    if (blockIdx.x == 0 || blockIdx.x == 173 || blockIdx.x == 511) {
        check_forward<0>(); check_forward<1>(); check_forward<2>();
        check_forward<3>(); check_forward<4>(); check_forward<5>();
    }
}

U edges = 0;
void check_edges() {
    const S h = D/2;
    for (S a : {-h,0,h}) for (S b : {-h,0,h})
    for (I lo : {-unit/2,-unit/2+1,I(-1),I(0),I(1),unit/2-1})
    for (I prev : {-unit/2,-unit/2+1,I(-1),I(0),I(1),unit/2-1})
    for (U pos : {0u,1u}) {
        const Wide raw = value({lo,a})+(pos ? 1 : -1)*value({prev,b});
        const Center c = recenter({lo,a},{prev,b},pos,D);
        assert(c.correction == correction(raw));
        const Wide centered = raw-Wide(c.correction)*D*unit;
        assert(value(c.digit) == centered);
        for (S extra : {-(1<<24)-1,-1,0,1,(1<<24)+1}) {
            const Wide x = centered+extra;
            const Packed p = pack(c.digit,extra);
            assert(p.lo == U(x) && p.mid == U(x>>32) && p.hi == S(x>>64));
            ++edges;
        }
    }
}

int main() {
    for (S a=-32768; a<=32767; ++a) {
        const U pair = pack_high(a,-1-a);
        assert(unpack_high(pair,14) == a && unpack_high(pair,15) == -1-a);
    }
    for (S odd : {77137917,77137957,82162053,90999989}) {
        D = odd;
        check_edges();
    }
    std::fill_n(next_bit,length,2);
    for (blockIdx.x=0; blockIdx.x<512; ++blockIdx.x) {
        if (blockIdx.x%3 == 0) { D=90999989; check_block<1>(); }
        else if (blockIdx.x%3 == 1) { D=77137957; check_block<3>(); }
        else { D=82162053; check_block<5>(); }
    }
    assert(forward_count == 3*6*tile && rejected == 23);
    std::printf("Interior %u, halos %u, signed edges %u, high pairs 65536, forward %u, rejected %u\n",
                length,length/4,edges,forward_count,rejected);
}
"""


def section(text, start, stop):
    begin = text.index(start)
    return text[begin:text.index(stop, begin)]


def program():
    header = (HERE/"gfn_boundary.cuh").read_text()
    lazy = (ARCHIVE/"quartet_lazy.cuh").read_text()
    carry = (ARCHIVE/"quartet_lazy_carry.cuh").read_text()
    bench = (ARCHIVE/"quartet_bench.cu").read_text()
    kernel = section(header, "__global__ void", "inline void launch")
    # The halo needs a producer barrier. Each transpose must wait before
    # reusing shared memory and again after writing its own permutation.
    assert kernel.index("prepare_halos<") < kernel.index("__syncthreads()") < kernel.index("carry_digit<")
    assert re.findall(r"forward_field<(\d+)>", kernel) == list("012345")
    reorder = section(bench, "void reorder(", "__constant__")
    before, write, read = reorder.split("__syncthreads();")
    assert "temp[" not in before and "temp[slot<From,Width>" in write and "temp[slot<To,Width>" in read
    helpers = section(header, "constexpr U full_warp", "template<U Multiplier>\n__global__")
    helpers = helpers.replace("U* forward,", "Output& forward,")
    pieces = {
        "DEVICE_HELPERS": helpers,
        "PACK_BODY": section(kernel, "Digits digits;", "forward_field<0>"),
        "FIELDS": section(lazy, "constexpr U primes[]", "__constant__"),
        "SHOUP": section(lazy, "struct Shoup {", "template<class Field>\nvoid prepare"),
        "RUN": section(lazy, "template<int Levels, bool Inverse, int Base", "// Save the final doubling"),
        "RESIDUE": section(carry, "template<U q>\n__device__ __forceinline__ U residue", "template<U a>"),
        "SLOT": section(bench, "template<int Stride, int Width>", "template<int From, int To, int Width>"),
    }
    code = PROGRAM
    for key, source in pieces.items():
        code = code.replace(key, source)
    return code


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    with TemporaryDirectory() as folder:
        executable = Path(folder)/"boundary"
        subprocess.run(["clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
                        "-I", str(HERE), "-x", "c++", "-", "-o", executable],
                       input=program(), text=True, check=True, timeout=20)
        subprocess.run([executable], check=True, timeout=30)
