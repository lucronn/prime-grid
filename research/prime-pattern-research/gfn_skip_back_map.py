"""Replay the original final inverse join and scatter against a carry-side root map."""

from argparse import ArgumentParser
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_skip_front_map import COMPILER, LAYOUT


def replay(one, four, ring):
    start = four.index("inline void make_roots(")
    end = four.index("\n}", start)+2
    other = four[start:end].replace("void make_roots(", "void make_roots_four(")
    assert one.startswith(four[:start]) and one.endswith(four[end:])
    body = one.split("void ring_columns(", 1)[1].split("\n}", 1)[0]
    join = next(line for line in body.splitlines() if "x = column_run<true,1,1>" in line)
    assert join.strip().endswith("(x,q,table,1+8*(first-2)+(lane&7));")
    keep = ("    constexpr int output_pitch", "    const int outer", "    const int outside",
            "    const int inside", "    const int first")
    index = [line for line in body.splitlines() if line.startswith(keep)]
    assert len(index) == 5
    writes = body[body.index("    U* out0 ="):]
    assert writes.count("] = U(x.r") == 16
    lane = ring[ring.index("int virtual_lane("):]
    lane = lane[:lane.index("\n}")+2]
    assert "const int field = narrow ? 4+(id-carry_blocks)/4 : piece/2;" in ring
    assert "const int offset = narrow ? 8*(id&3) : 16*(piece&1);" in ring
    return r"""
#include "gfn_pair_transform.cuh"
#include <array>
#include <cassert>
#include <cstdio>
#include <cstring>
#include <memory>

namespace pair_transform::detail {
""" + other + "\n}\n" + lane + r"""
using namespace pair_transform;
using namespace pair_transform::detail;
constexpr int width=32, rows=512, plane=width*rows, tiles=128, stride=tiles*width;
using Values = std::array<S,16>;
static_assert(size == plane*tiles && sizeof(Values) == sizeof(ColumnWords) && fields == 11);

template<bool Held, bool Join>
void scatter(U* dst, const Bank* table, int lane, const Values& values) {
    constexpr bool Inverse = true;
    const S q = table->first[0].value;
    ColumnWords x;
    std::memcpy(&x,values.data(),sizeof(x));
""" + "\n".join(index) + "\n    if constexpr (Join) {\n" + join + "\n    }\n" + writes + r"""
}

// Physical row and degree only. No access to inverse registers or permutation.
Root at(const Bank& table, int field, int row, int col) {
    const int first_row = row&~15;
    const int degree = field<6 ? col&7 : 0;
    const auto& pair = table.scaled[8*((first_row>>4)&1)+degree];
    return row<256 ? pair.a : pair.b;
}

S rounded(S x, Root root, S q) {
    const int64_t estimate = (int64_t(x)*root.quotient+(int64_t(1)<<31))>>32;
    const int64_t value = int64_t(x)*root.value-estimate*q;
    assert(4*std::abs(value) <= 3ll*q);
    assert(value == oriented::times(x,root,q));
    return S(value);
}

template<bool Held>
void replay(const Bank& bank, int field) {
    const bool narrow = Held && (field==4 || field==5);
    const int step = narrow ? 8 : 16;
    const int pitch = Held ? stride : width;
    const S q = bank.first[0].value;
    const int base = Held ? (tiles-1)*width : 0;
    const int capacity = Held ? size : 3*plane;
    std::vector<U> reference(capacity), raw(capacity), tags(capacity);
    std::array<U,plane> seen{};
    U seed = 2026122189u+q;
    constexpr S edge[] = {0,1,-1,INT32_MIN,INT32_MAX,-2141433607,2141433607};
    int bootstraps=0;
    for (int tile=Held ? tiles-1 : 0; tile<(Held ? tiles : tiles-1); ++tile) {
        const int start = Held ? base : tile%3*plane;
        for (int offset=0; offset<width; offset+=step) {
            for (int thread=0; thread<32*step; ++thread) {
                const int lane = virtual_lane(thread,narrow);
                Values input, unweighted;
                for (int j=0; j<16; ++j) {
                    seed = 1664525u*seed+1013904223u;
                    const int which = (lane+tile+j)&15;
                    input[j] = which<7 ? edge[which] : S(seed);
                }
                for (int j=0; j<8; ++j) {
                    const U a = U(input[j]), b = U(input[j+8]);
                    unweighted[j] = S(a+b);
                    unweighted[j+8] = S(b-a);
                }
                scatter<Held,true>(reference.data()+start+offset,&bank,lane,input);
                scatter<Held,false>(raw.data()+start+offset,&bank,lane,unweighted);
                if (tile == (Held ? tiles-1 : 0)) {
                    Values labels;
                    for (int r=0; r<16; ++r) labels[r] = 1+16*(512*offset+lane)+r;
                    scatter<Held,false>(tags.data()+start+offset,&bank,lane,labels);
                }
            }
        }
        if (tile == (Held ? tiles-1 : 0)) {
            for (int j=0; j<plane; ++j) {
                const int row = j/width, col = j%width;
                const int tag = int(tags[start+row*pitch+col])-1;
                assert(tag >= 0);
                const int r = tag%16, lane = (tag/16)%512, offset = tag/(512*16);
                assert(col==offset+(lane&15) && (col&7)==(lane&7));
                assert((row>=256)==(r>=8) && ((row>>4)&1)==((lane>>4)&1));
                const int thread = narrow ? (lane&119)|((lane>>4)&8)|((lane>>1)&128) : lane;
                const int slot = 16*(32*offset+thread)+r;
                assert(slot>=0 && slot<plane && ++seen[slot]==1);
            }
            for (U n: seen) assert(n==1);
        }
        for (int row=0; row<rows; ++row) for (int col=0; col<width; ++col) {
            const int pos = start+row*pitch+col;
            const Root root = at(bank,field,row,tile*width+col);
            const S weighted = rounded(S(raw[pos]),root,q);
            assert(weighted==S(reference[pos]));
            if (Held && col>=width-2) ++bootstraps;
        }
    }
    assert(bootstraps==(Held ? 2*rows : 0));
}

void controls(const Bank& bank, int field) {
    const S q = bank.first[0].value;
    for (int col=0; col<8; ++col) {
        const Root root = at(bank,field,256,col);
        const S y = rounded(1,root,q);
        assert(y != rounded(1,at(bank,field,0,col),q));
        assert(y != rounded(1,at(bank,field,272,col),q));
        assert(y != rounded(-1,root,q));
        assert(y != rounded(y,root,q));
        if (field<6) assert(y != rounded(1,at(bank,field,256,col^1),q));
    }
}

int main() {
    auto bank = std::make_unique<Bank>();
    for (int shift : {1,4}) {
        for (int field=0; field<fields; ++field) {
            if (shift==1) make_roots(bank.get(),primes[field]);
            else make_roots_four(bank.get(),primes[field]);
            controls(*bank,field);
            replay<false>(*bank,field);
            replay<true>(*bank,field);
        }
        std::printf("shift %d matched %d pitched, %d held, %d bootstrap words\n",
                    shift,fields*(size-plane),fields*plane,fields*rows*2);
    }
}
"""


def check(staged):
    one, four = staged/"packed_one", staged/"packed_four"
    for name in ("gfn_oriented.cuh", "gfn_dither_ntt.h", "gfn_ring_kernel.cuh"):
        assert (one/name).read_bytes() == (four/name).read_bytes()
    with TemporaryDirectory() as tmp:
        path = Path(tmp)
        source, binary = path/"back.cpp", path/"back"
        source.write_text(replay((one/LAYOUT).read_text(), (four/LAYOUT).read_text(),
                                 (one/"gfn_ring_kernel.cuh").read_text()))
        run([*COMPILER, "-I", one, source, "-o", binary], check=True, timeout=20)
        run([binary], check=True, timeout=10)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertion checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("staged", type=Path, help="parent of packed_one and packed_four")
    check(parser.parse_args().staged)
