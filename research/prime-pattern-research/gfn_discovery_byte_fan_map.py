"""Check the byte fan's actual host address paths against scalar K's logical tags."""

from argparse import ArgumentParser
from array import array
from collections import Counter
from itertools import product
from pathlib import Path
import re
from subprocess import check_output, run
from tempfile import TemporaryDirectory

from gfn_discovery_split_lanes import check_side, check_source, root_sectors

HERE = Path(__file__).resolve().parent
WORDS = 8192
WARPS = range(16)
REGISTERS = range(16)

# Read ports see their physical word index. Write ports receive a unique
# lane/register tag. Replace only the inner arithmetic with the tag recorder.
PROBE = r"""
#include <cassert>
#include <cstdio>
#include <cstring>
#include <gfn_skipped_pair_transform.cuh>
using namespace folded_transform::detail;
using folded_transform::Compact;
using folded_transform::U;
static int lane;
static U inputs[8192];

template<class Tile>
void record(Tile& tile) {
    U labels[16];
    static_assert(sizeof(labels)==sizeof(tile));
    std::memcpy(inputs+16*lane,&tile,sizeof(tile));
    for (int r=0; r<16; ++r) labels[r] = 1+16*lane+r;
    std::memcpy(&tile,labels,sizeof(tile));
}

template<bool Inverse, int Levels, int Base>
ColumnWords trace_words(ColumnWords x, int, const Compact*, int start) {
    static_assert(Levels==4 && Base==32);
    assert(start==32+2*(lane/32)+(lane/8)%2);
    record(x);
    return x;
}

#define column_run trace_words
#include "gfn_discovery_byte_fan.cuh"
#undef column_run
using namespace fan;
static_assert(alignof(Panel)==32 && sizeof(Panel)==992);
static_assert(offsetof(Panel,head)==0 && offsetof(Panel,tail)==512);
static_assert(offsetof(Panel,first)==768 && offsetof(Panel,last)==832);
static_assert(offsetof(Panel,unit)==960 && offsetof(Panel,shift)==968);

template<bool Inverse, bool Inside>
void trace() {
    constexpr bool read_image = Inside==Inverse;
    U image[16384]{}, shared[8192]{};
    Quad scratch[2048];
    for (int i=0; i<(read_image ? 16384 : 8192); ++i)
        (read_image ? image : shared)[i] = i;
    std::memcpy(scratch,shared,sizeof(scratch));
    for (lane=0; lane<512; ++lane) {
        if constexpr (Inside) {
            inner<Inverse,Compact>(image,scratch,nullptr,lane,1);
        } else if constexpr (Inverse) {
            Frame packet;
            transfer<true>(packet,scratch,lane);
            record(packet);
            write<true>(image,scratch,nullptr,lane,1,packet);
        } else {
            Frame packet = read<false>(image,scratch,nullptr,lane,1);
            record(packet);
            transfer<false>(packet,scratch,lane);
        }
    }
    std::memcpy(shared,scratch,sizeof(scratch));
    U outputs[8192]{};
    int count = 0;
    for (int i=0; i<(read_image ? 8192 : 16384); ++i) {
        U tag = (read_image ? shared : image)[i];
        if (!tag) continue;
        assert(tag<=8192 && !outputs[tag-1]);
        outputs[tag-1] = i+1;
        ++count;
    }
    assert(count==8192);
    for (U& word : outputs) --word;
    std::fwrite(read_image ? inputs : outputs,sizeof(U),8192,stdout);
    std::fwrite(read_image ? outputs : inputs,sizeof(U),8192,stdout);
}

int main() {
    trace<false,false>();
    trace<false,true>();
    trace<true,false>();
    trace<true,true>();
}
"""


def capture(folder):
    check_source(folder / "gfn_skipped_pair_transform.cuh")
    binary = folder / "fan_addresses"
    run(["clang++", "-std=c++17", "-DCOLUMN_KERNELS", "-I", folder, "-I", HERE,
         "-isystem", "/opt/homebrew/include", "-x", "c++", "-", "-o", binary],
        input=PROBE, text=True, check=True)
    data = array("I")
    data.frombytes(check_output([binary]))
    assert len(data) == 8*WORDS
    return iter(data[i:i+WORDS] for i in range(0, len(data), WORDS))


def image_requests(addresses):
    # A half-plane starts at either column 0 or column 16, both sector aligned.
    assert {word+half for word in addresses for half in (0, 16)} == set(range(2*WORDS))
    for warp, r in product(WARPS, REGISTERS):
        words = addresses[512*warp+r:512*(warp+1):16]
        assert len(set(words)) == 32 and len({word//8 for word in words}) == 4


def banks(addresses, width):
    assert sorted(addresses) == list(range(WORDS))
    groups = 0
    for start, r in product(range(0, 512, 32//width), range(0, 16, width)):
        used = set()
        for lane in range(start, start+32//width):
            pos = 16*lane+r
            base = addresses[pos]
            assert base % width == 0
            for i in range(width):
                assert addresses[pos+i] == base+i
                used.add((base+i) % 32)
        assert len(used) == 32
        groups += 1
    assert groups == 256


def tags(image, shared, inverse, inside):
    image_requests(image)
    banks(shared, 2 if inside else 4)
    table = {}
    for index, word in enumerate(image):
        lane, digit = divmod(index, 16)
        warp, thread = divmod(lane, 32)
        if inside:
            # Interchange K lane bits 3 and 4 without changing its warp.
            logical = lane ^ (24 if (thread//8) in (1, 2) else 0)
            branch, column = divmod(logical, 16)
            row = branch+32*digit
            mask = 8*(branch % 2) if inverse else 4*(branch % 4)
            lower = digit ^ mask
        else:
            group, t = divmod(thread, 4)
            column = 8*(warp//8)+group
            side, rest = divmod(digit, 8)
            v, bit = divmod(rest, 2)
            lower = 2*(warp % 8)+bit
            if inverse:
                # Each pair at the inverse output is separated by four powers.
                power = (0, 4, 1, 5, 2, 6, 3, 7)[2*t+side]
                branch = 4*(t+4*side)+v
            else:
                # K's physical common/private input columns in the byte matrix.
                physical = ((0, 1, 4, 5), (2, 3, 6, 7))[side][t]
                power = (0, 4, 1, 5, 2, 6, 3, 7)[physical]
                branch = 4*(2*t+side)+v
            row = 64*power+16*v+lower
        assert word == 32*row+column
        table[shared[index]] = (16*branch+lower)*16+column
    assert len(set(table.values())) == WORDS
    return table


def sectors(offset, size, indices):
    addresses = {offset+size*i for i in indices}
    assert all(a % size == 0 and a//32 == (a+size-1)//32 for a in addresses)
    return len({a//32 for a in addresses})


def tables(inverse):
    """Count separate warp requests before caching in the standalone Bank layout."""
    totals = [0]*6
    for warp in WARPS:
        rows = [32*warp+16*(t % 2)+8*(t//2)+c for t in range(4) for c in range(8)]
        assert sorted(rows) == list(range(32*warp, 32*(warp+1)))
        totals[0] += root_sectors(rows, 16, inverse)
        totals[1] += sectors(8*(6+32*inverse), 8, [u//16 for u in rows])
        totals[2] += sectors(0, 16, range(32))+sectors(512, 8, range(32))
        totals[3] += sum(sectors(base, 16, range(4)) for base in (768, 832, 896))
        totals[4] += sectors(960, 8, [0])+inverse*sectors(968, 4, [0])
        totals[5] += sectors(8*(2+2*inverse), 8, (0, 1))
    assert totals == [112, 16, 384, 96, 16+16*inverse, 16]
    return totals


def native_totals(folder):
    """Account for merged and repeated uniform loads in the assembled bodies."""
    from gfn_discovery_byte_fan_audit import kernels, opcode, words

    code = kernels((folder/"cuobjdump.txt").read_text(), False)
    assert code == kernels((folder/"nvdisasm.txt").read_text(), True)
    for name, lines in sorted(code.items()):
        inverse = name.endswith("I")
        proposed = name.startswith("M")
        uniform, varying = [], Counter()
        for line in lines:
            op = opcode(line)
            if not op.startswith("LDG"):
                continue
            source = re.search(r"\[UR\d+(?:\+(0x[\da-f]+))?\]", line)
            size = 4*words(op)
            if source:
                uniform.append((int(source[1] or "0", 16), size))
            else:
                varying[size] += 1
        # Data, first roots and tail, twins and panel vectors.
        assert varying == {4: 16, 8: 2, 16: 11 if proposed else 14}
        assert sorted(uniform) == {
            "KF": [(0, 16), (4, 4)],
            "KI": [(0, 8), (4, 4), (8, 8)],
            "MF": [(0, 4), (4, 4), (960, 8)],
            "MI": [(0, 8), (960, 8), (968, 4)],
        }[name]
        twins, first, coeff, neighbors, unit, base2_first = tables(inverse)
        outer = coeff+neighbors+unit if proposed else 112+base2_first
        fixed = 16*sum(sectors(off, size, [0]) for off, size in uniform if off < 960)
        print(name, "outer/inner/fixed/total table sectors",
              outer, twins+first, fixed, outer+twins+first+fixed)


def verify(packets):
    for inverse in (False, True):
        outer, inner = (tags(next(packets), next(packets), inverse, inside)
                        for inside in (False, True))
        assert outer == inner
        # K uses a different physical placement. Compare its raw logical tags.
        references = []
        for stride in (256, 16):
            reference, conflicts, twins = check_side(list(range(512)), stride, inverse)
            assert conflicts == 0 and twins == 112
            references.append(reference)
        assert references[0] == references[1]
        for tag in outer.values():
            slot = tag ^ (tag >> 4) ^ ((tag >> 8) & 16)
            assert references[0][slot] == tag
        # Drop the orientation flip on odd rows. Every such register must fail.
        damaged = 0
        delta = 8 if inverse else 4
        for addr, tag in outer.items():
            if (tag//256) % 2:
                wrong = inner[addr ^ (delta*512)]
                assert wrong == tag ^ (delta*16)
                damaged += wrong != tag
        assert damaged == 4096
        print("I" if inverse else "F", "shared tags, wrong odd rows", len(outer), damaged,
              "Base32 twins/first, panel coefficients/neighbors/unit+shift, K Base2 first",
              tables(inverse))
    print("Each port per direction: 256 bank groups, 256 image requests of 4 sectors")
    print("Two aligned panels per field, bytes", 2*992)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--native", type=Path, help="Optional assembled fan directory")
    args = parser.parse_args()
    from gfn_family_column_middle import sources

    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        for name, contents in sources().items():
            (root / name).write_text(contents)
        verify(capture(root))
    if args.native:
        native_totals(args.native)
