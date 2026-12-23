"""Replay the two GFN strip column widths against direct polynomial evaluations."""

from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from gfn_compact_host import ARCHIVE, HERE
from gfn_tail_host import FIELDS


PROGRAM = r"""
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <random>

using U = uint32_t;
using W = uint64_t;
using std::min;

#define __device__
#define __forceinline__ inline
struct uint2 { U x, y; };
inline uint2 make_uint2(U x, U y) { return {x,y}; }
inline U __umulhi(U x, U y) { return W(x)*y >> 32; }
namespace lazy {
SHOUP_SOURCE
}

using Tile = std::array<U,4096>;
using Roots = std::array<uint2,512>;
using Powers = std::array<U,1024>;
constexpr U sentinel = 0xffffffffu;
constexpr U seed = 17909;
std::mt19937 rng(seed);
int banks = 0, checked = 0, roundtrips = 0, rejected = 0;

// Execute all 512 lanes three times. First collect the writes of the first
// transpose, then of the second, then read both complete snapshots. Writes
// outside the selected phase land in a separate buffer.
Tile snapshots[2], discard;
int phase, barriers;
U* arrive() {
    assert(barriers < 4);
    const int pass = barriers/2;
    const bool writing = barriers%2 == 0;
    ++barriers;
    return writing && phase != pass ? discard.data() : snapshots[pass].data();
}
#define __syncthreads() scratch = arrive()
#include "gfn_strip_columns.cuh"
#undef __syncthreads

template<int Width, int Stride>
void check_layout() {
    bool seen[512*Width] = {};
    for (int warp=0; warp<2*Width; ++warp) {
        for (int i=0; i<8; ++i) {
            U mask = 0;
            for (int lane=32*warp; lane<32*(warp+1); ++lane) {
                const int slot = gfn_strip::column_slot<Stride,Width>(lane,i);
                assert(slot >= 0 && slot < 512*Width && !seen[slot]);
                seen[slot] = true;
                mask |= 1u << (slot%32);
            }
            assert(mask == 0xffffffffu);
            ++banks;
        }
    }
}

template<int Width, bool Inverse>
Tile run(const Tile& input, U q, const Roots& roots) {
    Tile output{};
    for (auto& snapshot : snapshots) snapshot.fill(0);
    for (phase=0; phase<3; ++phase) {
        for (int lane=0; lane<512; ++lane) {
            U x[8];
            for (int i=0; i<8; ++i)
                x[i] = lane < 64*Width ? input[lane+64*Width*i] : sentinel;
            barriers = 0;
            gfn_strip::columns<Width,Inverse>(x,q,roots.data(),nullptr,lane);
            assert(barriers == 4);
            for (int i=0; i<8; ++i) {
                if (lane >= 64*Width) assert(x[i] == sentinel);
                else output[lane+64*Width*i] = x[i];
            }
        }
    }
    for (const auto& snapshot : snapshots)
        for (int i=512*Width; i<4096; ++i) assert(snapshot[i] == 0);
    return output;
}

// Forward spectra evaluate at the odd powers of a primitive 1024th
// root in bit-reversed logical row order. Inverse is the transpose
// with reciprocal roots, without dividing by 512.
U frequency(U physical) {
    U row = 8*(physical%64)+physical/64;
    U reverse = 0;
    for (int i=0; i<9; ++i) {
        reverse = 2*reverse + row%2;
        row /= 2;
    }
    return 2*reverse+1;
}

template<int Width, bool Inverse>
Tile direct(const Tile& input, U q, const Powers& powers) {
    Tile result{};
    for (U i=0; i<512; ++i) {
        unsigned __int128 sum[Width] = {};
        for (U j=0; j<512; ++j) {
            const U exponent = Inverse ? (1024-frequency(j))*i : frequency(i)*j;
            const W weight = powers[exponent%1024];
            for (int c=0; c<Width; ++c) sum[c] += weight*input[j*Width+c];
        }
        for (int c=0; c<Width; ++c) result[i*Width+c] = sum[c]%q;
    }
    return result;
}

template<int Width, bool Inverse>
void check(U q, const Roots& roots, const Powers& powers) {
    constexpr int size = 512*Width;
    const U bound = (Inverse ? 2 : 4)*q;
    const U edges[] = {0,1,q-1,q,q+1,bound-2,bound-1,bound/2};
    for (int mode=0; mode<4; ++mode) {
        Tile input{};
        for (int i=0; i<size; ++i) {
            if (mode == 0) input[i] = bound-1;
            if (mode == 1) input[i] = edges[(i+i/Width)%8];
            if (mode == 2 && i/Width == 1+67*(i%Width)) input[i] = i%Width+1;
            if (mode == 3) input[i] = rng()%bound;
        }
        const Tile expected = direct<Width,Inverse>(input,q,powers);
        Tile actual = run<Width,Inverse>(input,q,roots);
        auto matches = [&](const Tile& values) {
            for (int i=0; i<size; ++i)
                if (values[i] >= bound || values[i]%q != expected[i]) return false;
            return true;
        };
        assert(matches(actual));
        checked += size;
        if (mode == 3) {
            Roots damaged = roots;
            std::swap(damaged[2],damaged[3]);
            assert(!matches(run<Width,Inverse>(input,q,damaged)));
            Tile wrong = actual;
            std::swap(wrong[0],wrong[1]);
            assert(!matches(wrong));
            for (U i=0; i<512; ++i)
                for (int c=0; c<Width; ++c)
                    wrong[(8*(i%64)+i/64)*Width+c] = actual[i*Width+c];
            assert(!matches(wrong));
            rejected += 3;
        }
        if (!Inverse) {
            for (int i=0; i<size; ++i)
                if (actual[i] >= 2*q) actual[i] -= 2*q;
            const Tile back = run<Width,true>(actual,q,roots);
            for (int i=0; i<size; ++i)
                assert(back[i] < 2*q && back[i]%q == W(512)*input[i]%q);
            roundtrips += size;
        }
    }
}

void field(U q, U psi) {
    Roots roots;
    roots[0] = lazy::Shoup::encode(1,q);
    for (int span=1; span<512; span*=2) {
        W t = psi;
        for (int i=span; i<(1<<20); i*=2) t = t*t%q;
        for (int j=0; j<span; ++j)
            roots[span+j] = lazy::Shoup::encode(roots[j].x*t%q,q);
    }
    W omega = psi;
    for (int i=0; i<12; ++i) omega = omega*omega%q;
    Powers powers;
    powers[0] = 1;
    for (int i=1; i<1024; ++i) powers[i] = powers[i-1]*omega%q;
    assert(powers[512] == q-1 && powers[1023]*omega%q == 1);
    check<2,false>(q,roots,powers);
    check<2,true>(q,roots,powers);
    check<8,false>(q,roots,powers);
    check<8,true>(q,roots,powers);
}

int main() {
    check_layout<2,64>(); check_layout<2,8>(); check_layout<2,1>();
    check_layout<8,64>(); check_layout<8,8>(); check_layout<8,1>();
    FIELD_CALLS
    assert(banks == 480 && checked == 245760 && roundtrips == 122880 && rejected == 72);
    std::printf("Seed %u, conflict-free warp accesses %d, direct outputs %d, "
                "round-trip outputs %d, rejected %d\n",seed,banks,checked,roundtrips,rejected);
}
"""


def program():
    lazy = (ARCHIVE/"quartet_lazy.cuh").read_text()
    for i, name in enumerate(("primes", "roots")):
        values = lazy.split(name+"[] = {")[1].split("}")[0]
        assert list(map(int, values.split(","))) == [row[i] for row in FIELDS]
    shoup = lazy[lazy.index("struct Shoup {"):lazy.index("template<class Field>\nvoid prepare")]
    calls = "\n    ".join(f"field({q},{psi});" for q, psi in FIELDS)
    return PROGRAM.replace("SHOUP_SOURCE", shoup).replace("FIELD_CALLS", calls)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    with TemporaryDirectory() as folder:
        executable = Path(folder)/"columns"
        subprocess.run(["clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
                        "-I", str(HERE), "-x", "c++", "-", "-o", executable],
                       input=program(), text=True, check=True, timeout=20)
        subprocess.run([executable], check=True, timeout=30)
