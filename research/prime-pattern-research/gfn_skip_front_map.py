"""Compare a carry-side root map against the original pitched forward split."""

from argparse import ArgumentParser
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

LAYOUT = "gfn_pair_transform.cuh"
COMPILER = ["clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
            "-fsanitize=undefined", "-fno-sanitize-recover=all"]


def replay(one, four):
    """Reuse the old column loads and first butterfly, including its start expression."""
    begin = four.index("inline void make_roots(")
    end = four.index("\n}", begin)+2
    other = four[begin:end].replace("void make_roots(", "void make_roots_four(")
    assert one.startswith(four[:begin]) and one.endswith(four[end:])
    body = one.split("void ring_columns(", 1)[1].split("\n}", 1)[0]
    assert body == four.split("void ring_columns(", 1)[1].split("\n}", 1)[0]
    reads, remainder = body.split("    if constexpr (!Inverse) {", 1)
    keep = ("    const int ", "    constexpr int ", "    const U* in", "    x.r")
    loads = [line for line in reads.splitlines() if line.startswith(keep) and "int second" not in line]
    assert len(loads) == 25
    split = remainder.splitlines()[1].strip()
    assert split.startswith("x = column_run<false,1,1>(x,q,table,")
    start = split.split("table,")[1].split(");")[0]
    registers = ", ".join(f"x.r{i}" for i in range(16))
    return r"""
#include "gfn_pair_transform.cuh"
#include <array>
#include <cassert>
#include <cstdio>
#include <memory>
#include <numeric>

namespace pair_transform::detail {
""" + other + r"""
}
using namespace pair_transform;
using namespace pair_transform::detail;

constexpr int rows = 512, pitch_words = 32, plane = rows*pitch_words;
constexpr int tiles = 128;
static_assert(plane*tiles == size && fields == 11);
struct Input {
    std::array<S,16> word;
    int start;
};

template<bool Split>
Input read(const U* src, const Bank* table, int thread) {
    const struct { int x; } threadIdx{thread};
    constexpr bool Inverse = false, Held = false;
    const S q = table->first[0].value;
    ColumnWords x;
""" + "\n".join(loads) + """
    static_assert(input_pitch == 32 && output_pitch == 4096);
    if constexpr (Split) """ + split + """
    return {{{""" + registers + """}}, """ + start + r"""};
}

void positions(const Bank* table) {
    std::array<U,plane> tags;
    std::iota(tags.begin(),tags.end(),0u);
    std::array<int,plane> seen{};
    for (int offset : {0,16}) for (int lane=0; lane<512; ++lane) {
        const auto input = read<false>(tags.data()+offset,table,lane);
        for (int r=0; r<16; ++r) {
            const int slot = input.word[r];
            assert(0 <= slot && slot < plane && ++seen[slot] == 1);
            const int row = slot/32, col = slot%32;
            assert((row>=256) == (r>=8));
            assert(input.start == 1+8*((row>>4)&1)+(col&7));
            assert(col == offset+(lane&15));
            if (r<8) assert(input.word[r+8]-slot == plane/2);
        }
    }
    for (int n: seen) assert(n == 1);
}

// The carry has a physical row and low three column bits, no column register ID.
S moved(const Bank& table, int row, int col, S x) {
    const auto& roots = table.front[8*((row>>4)&1)+(col&7)];
    const S q = table.first[0].value;
    if (row>=256) return oriented::times(x,roots.b,q);
    if (q>=S(first_min)) return oriented::times(x,roots.a,q);
    const S copy = oriented::times(x,Root{1,0},q);
    assert(copy == x);
    return copy;
}

void controls(const Bank& table, int field) {
    const S q = table.first[0].value;
    for (int i=0; i<8; ++i) {
        const S plus = moved(table,256,i,1);
        assert(plus != moved(table,272,i,1)); // stale orientation
        assert(plus != moved(table,0,i,1));   // wrong arm
        if (field<6) assert(plus != moved(table,256,i^1,1));
    }
    // A unit weight can change the signed representative even though
    // the residue is unchanged. The T-side lower arm bypasses it entirely.
    assert(moved(table,0,0,q-1) == (field<6 ? -1 : q-1));
}

void exercise(const Bank& table, int field) {
    const S q = table.first[0].value;
    controls(table,field);
    const S edge[] = {0,1,-1,q-1,1-q,q/2,-q/2,q/2+1,-q/2-1};
    std::array<U,3*plane> raw, shifted;
    U state = 20261221u+q;
    for (int tile=0; tile<tiles; ++tile) {
        const int slot = tile%3*plane;
        for (int j=0; j<plane; ++j) {
            state = 1664525u*state+1013904223u;
            const int test = (j+tile)%16;
            const S x = test<9 ? edge[test] : S(int64_t(state%(2u*q-1u))-(q-1));
            raw[slot+j] = U(x);
            shifted[slot+j] = U(moved(table,j/32,32*tile+j%32,x));
        }
        for (int offset : {0,16}) for (int lane=0; lane<512; ++lane) {
            const auto old = read<true>(raw.data()+slot+offset,&table,lane);
            const auto now = read<false>(shifted.data()+slot+offset,&table,lane);
            for (int i=0; i<8; ++i) {
                const S a = now.word[i], b = now.word[i+8];
                assert(a+b == old.word[i] && a-b == old.word[i+8]);
            }
        }
    }
}

int main() {
    auto bank = std::make_unique<Bank>();
    for (int shift: {1,4}) {
        for (int field=0; field<fields; ++field) {
            if (shift==1) make_roots(bank.get(),primes[field]);
            else make_roots_four(bank.get(),primes[field]);
            if (field==0) positions(bank.get());
            exercise(*bank,field);
        }
        std::printf("shift %d, %d slots, %d signed split outputs, %d original root products\n",
                    shift,plane,fields*size,6*size+5*(size/2));
    }
}
"""


def check(staged):
    one, four = staged/"scaled_one", staged/"scaled_four"
    for name in ("gfn_oriented.cuh", "gfn_dither_ntt.h"):
        assert (one/name).read_bytes() == (four/name).read_bytes()
    with TemporaryDirectory() as tmp:
        path = Path(tmp)
        source, binary = path/"front.cpp", path/"front"
        source.write_text(replay((one/LAYOUT).read_text(), (four/LAYOUT).read_text()))
        run([*COMPILER, "-I", one, source, "-o", binary], check=True, timeout=20)
        run([binary], check=True, timeout=10)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertion checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("staged", type=Path, help="original scaled_one and scaled_four parent")
    check(parser.parse_args().staged)
