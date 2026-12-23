"""Replay the 8192-word middle GPU kernel against linear polynomial squares."""

from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from gfn_compact_host import ARCHIVE, HERE
from gfn_tail_host import FIELDS


PROGRAM = r"""
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdio>
#include <memory>
#include <random>
#include <stdexcept>
#include <vector>
#include "gfn_tail.cuh"

using U = uint32_t;
using W = uint64_t;
using std::min;
struct uint2 { U x, y; };
inline uint2 make_uint2(U x, U y) { return {x,y}; }
inline U __umulhi(U x, U y) { return U(W(x)*y >> 32); }
struct { U x, y; } blockIdx, threadIdx;
#define __device__
#define __global__
#define __shared__
#define __forceinline__ inline
#define __launch_bounds__(...)

namespace transform {
constexpr int size = 1 << 22;
POWER
PACK
SLOT

// Replay the complete lane program once per transpose, then once for
// the final output. Read only snapshots completed by all 256 lanes.
constexpr int passes = 8;
U snapshot[passes][4096];
int stage, pass;
template<int From, int To, int Width>
void reorder(U* x, U*, int lane) {
    assert(pass < passes);
    for (int i=0; i<16; ++i) {
        if (pass == stage) snapshot[pass][slot<From,Width>(lane,i)] = x[i];
        if (pass < stage) x[i] = snapshot[pass][slot<To,Width>(lane,i)];
    }
    ++pass;
}
}

namespace lazy {
using transform::size;
constexpr int fields = 6;
constexpr int length = size/2;
FIELDS
U moduli[fields];
SHOUP
PREPARE
RUN
}
#include "gfn_strip_middle.cuh"

constexpr int width = 8192;
using Row = std::array<U,width>;
constexpr U seed = 18423;
std::mt19937 rng(seed);

// Canonical radix-two transform, independent of the device root packing,
// tile permutation, lazy ranges, doubled inverse and Montgomery fold.
void transform_linear(std::vector<U>& a, U root, U q) {
    const int n = int(a.size());
    for (int i=1, j=0; i<n; ++i) {
        int bit = n >> 1;
        while (j & bit) {
            j ^= bit;
            bit >>= 1;
        }
        j ^= bit;
        if (i<j) std::swap(a[i],a[j]);
    }
    for (int len=2; len<=n; len*=2) {
        const U step = transform::power(root,n/len,q);
        for (int start=0; start<n; start+=len) {
            W w = 1;
            for (int i=start; i<start+len/2; ++i) {
                const U x = a[i], y = U(w*a[i+len/2]%q);
                a[i] = (x+y)%q;
                a[i+len/2] = (x+q-y)%q;
                w = w*step%q;
            }
        }
    }
}

Row oracle(const Row& input, U q, U psi, U twist) {
    // Zero padding gives the ordinary degree-16382 square. Reduce it
    // modulo X^8192 - twist and apply the twelve inverse doublings.
    std::vector<U> a(2*width);
    for (int i=0; i<width; ++i) a[i] = input[i]%q;
    const U root = transform::power(psi,256,q);
    assert(transform::power(root,width,q) == q-1);
    transform_linear(a,root,q);
    for (U& v : a) v = U(W(v)*v%q);
    transform_linear(a,transform::power(root,q-2,q),q);
    const U inv_length = transform::power(2*width,q-2,q);
    const U scale = transform::power(transform::power(2,20,q),q-2,q);
    assert((W(scale)*512%q)*2048%q == 1);
    Row result;
    for (int i=0; i<width; ++i) {
        const W folded = (a[i]+W(twist)*a[i+width])%q;
        result[i] = U(folded*inv_length%q*scale%q);
    }
    return result;
}

U reversed(U value, int bits) {
    U out = 0;
    for (int k=0; k<bits; ++k) {
        out = (out << 1) + (value & 1);
        value >>= 1;
    }
    return out;
}

int rows_checked = 0, roots_checked = 0, rejected = 0;
void check_field(U field) {
    const U q = lazy::primes[field], psi = lazy::roots[field];
    lazy::moduli[field] = q;
    // Only one field and the selected physical rows need resident pages.
    std::unique_ptr<uint2[]> table(new uint2[lazy::fields*lazy::length]);
    std::unique_ptr<U[]> data(new U[lazy::fields*transform::size]);
    uint2* w = table.get()+field*lazy::length;
    lazy::prepare<lazy::Shoup>(w,field);

    auto check_root = [&](U address, U original) {
        const U value = transform::power(psi,reversed(original,21),q);
        assert(w[address].x == value && w[address].y == (W(value)<<32)/q);
        ++roots_checked;
    };
    for (U r=0; r<1024; ++r) check_root(r,r);
    for (U base : {1024u,16384u,262144u})
        for (U group=1; group*base<U(lazy::length); group*=2) {
            if (group>8) break;
            for (U sub=0; sub<group; ++sub)
                for (U j : {0u,1u,base/2,base-1})
                    check_root((group+sub)*base+j,(base+j)*group+sub);
        }

    for (U physical : {0u,1u,63u,64u,173u,255u,256u,338u,447u,448u,510u,511u}) {
        const U logical = 8*(physical%64)+physical/64;
        const U twist = transform::power(psi,(2*reversed(logical,9)+1)<<12,q);
        const U root = w[512+logical].x;
        assert(W(root)*root%q == twist && W(root)*w[1023-logical].x%q == q-1);
        // Invert the launch's complementary ordering independently.
        blockIdx = {physical < 256 ? 2*physical : 2*(511-physical)+1,field};
        U* row = data.get()+field*transform::size+physical*width;
        Row input;
        for (U& word : input) word = rng()%(4*q);
        if (physical == 0 || physical == 511) {
            const U edge[] = {0,1,q-1,q,2*q-1,2*q,3*q,4*q-1};
            for (U& word : input) word = edge[rng()%8];
        }
        if (physical == 64) {
            input.fill(0);
            input[width/2] = 1;
        }
        const Row expected = oracle(input,q,psi,twist);
        if (physical == 64) {
            assert((W(expected[0])<<20)%q == twist);
            for (int i=1; i<width; ++i) assert(expected[i] == 0);
        }

        auto matches = [&]() {
            for (transform::stage=0; transform::stage<=transform::passes; ++transform::stage) {
                std::copy(input.begin(),input.end(),row);
                for (threadIdx.x=0; threadIdx.x<256; ++threadIdx.x) {
                    transform::pass = 0;
                    gfn_strip::middle(data.get(),table.get());
                    assert(transform::pass == transform::passes);
                }
            }
            for (int i=0; i<width; ++i)
                if (row[i] >= 2*q || row[i]%q != expected[i]) return false;
            return true;
        };
        assert(matches());
        ++rows_checked;

        if (physical == 173) {
            auto reject = [&](int index, uint2 wrong) {
                const uint2 original = w[index];
                assert(wrong.x != original.x);
                w[index] = wrong;
                assert(!matches());
                w[index] = original;
                ++rejected;
            };
            reject(512+logical,w[512+logical+1]);
            reject(1023-logical,w[512+logical]);
            reject(1024+2*logical,w[1025+2*logical]);
            const U index = 2048+2*logical;
            const U unpacked = transform::power(psi,reversed(index,21),q);
            reject(index,lazy::Shoup::encode(unpacked,q));
        }
    }
}

int main() {
    for (U field=0; field<6; ++field) check_field(field);
    assert(rows_checked == 72 && rejected == 24);
    std::printf("Seed %u, packed-table checks %d, rows %d, outputs %d, rejected %d\n",
                seed,roots_checked,rows_checked,rows_checked*width,rejected);
}
"""


def section(source, start, end):
    begin = source.index(start)
    return source[begin:source.index(end, begin)]


def program():
    bench = (ARCHIVE/"quartet_bench.cu").read_text()
    lazy = (ARCHIVE/"quartet_lazy.cuh").read_text()
    for i, name in enumerate(("primes", "roots")):
        values = lazy.split(name+"[] = {")[1].split("}")[0]
        assert list(map(int, values.split(","))) == [row[i] for row in FIELDS]
    reorder = section(bench, "void reorder(", "__constant__")
    before, write, read = reorder.split("__syncthreads();")
    assert "temp[" not in before and "temp[slot<From,Width>" in write
    assert "temp[slot<To,Width>" in read
    fragments = {
        "POWER": section(bench, "U power(", "// W[j]"),
        "PACK": section(bench, "void pack(", "struct Field"),
        "SLOT": section(bench, "template<int Stride, int Width>", "template<int From"),
        "FIELDS": section(lazy, "constexpr U primes[]", "__constant__"),
        "SHOUP": section(lazy, "struct Shoup {", "template<class Field>\nvoid prepare"),
        "PREPARE": section(lazy, "template<class Field>\nvoid prepare", "template<int Levels"),
        "RUN": section(lazy, "template<int Levels", "// Save the final doubling"),
    }
    code = PROGRAM
    for label, body in fragments.items():
        code = code.replace(label, body)
    return code


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    with TemporaryDirectory() as folder:
        executable = Path(folder)/"middle"
        subprocess.run(["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
                        "-I", str(HERE), "-x", "c++", "-", "-o", executable],
                       input=program(), text=True, check=True, timeout=30)
        subprocess.run([executable], check=True, timeout=30)
