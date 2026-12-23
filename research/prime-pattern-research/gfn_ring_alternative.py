"""Reduce the address work in the signed floor octet's shared transposes."""

from array import array
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_dither_columns_ptx import kernel_bodies
from gfn_five_sources import _replace
from gfn_ring_banks import STUB, UNIT
from gfn_ring_t4 import Trial
from gfn_warp_floor import EXTRA, RUNTIME, WARP
from gfn_warp_vector import live_profile, outer_lane


COLUMN = """
// A physical word has digits (g, h>>1, r^orientation, h0^g, c).
PAIR_INLINE int inside_word(int lane, int i) {
    const int base = (lane&15) | ((lane^(lane>>4))&16) | ((lane&480)<<4);
    return base+32*i;
}

template<bool Inverse>
PAIR_INLINE int outside_word(int lane, int outer, int i) {
    const int base = (lane&31) | ((outer&240)<<1) | ((lane&16)<<8);
    const int mask = Inverse ? inverse_mask(i) : forward_mask(i);
    return (base ^ (mask<<5) ^ ((i&1)<<4)) + 512*(i>>1);
}
"""

MIDDLE = """
// Each row has sixteen live vectors and one pad vector. The pad shifts
// consecutive rows by exactly one four-bank group.
struct ScalarSlot {
    int group, cell;
};

template<int Stride>
PAIR_INLINE ScalarSlot scalar_slot(int lane, int i, int mask) {
    static_assert(Stride==256 || Stride==1);
    if constexpr (Stride==256) {
        const int logical = outer_lane(lane);
        return {17*(logical>>6)+(logical&15)+68*(i^mask),(logical>>4)&3};
    }
    return {17*(lane>>2)+(i^mask),lane&3};
}

PAIR_INLINE int vector_slot(int lane, int i, int mask) {
    return 68*(lane>>4)+17*((i^mask)>>2)+(lane&15);
}
"""


def column_layout(text):
    """Handle both ordinary and specialized column bodies, leaving their I/O intact."""
    start = text.index("template<int Stride>\nPAIR_INLINE int column_slot")
    end = text.index("template<bool Inverse>\n__global__", start)
    text = text[:start]+COLUMN+"\n"+text[end:]
    bodies = 1+int("void ring_columns(" in text)
    for op, inner_mask, inverse in (("store", "inverse", "false"), ("load", "forward", "true")):
        for stride, args in ((16, f"lane,{inner_mask}_mask(second)"), (256, "outer,0")):
            line = f"        const int {op} = column_slot<{stride}>({args});\n"
            if text.count(line) != bodies:
                raise ValueError("unexpected column base or mask")
            text = text.replace(line, "")
        for i in range(16):
            # The forward pass stores from the outside, the inverse loads there.
            outer = f"outside_word<{inverse}>(lane,outer,{i})"
            for stride, new in ((16, f"inside_word(lane,{i})"), (256, outer)):
                old = f"scratch[{op}^slot<{stride}>(0,{i})]"
                if text.count(old) != bodies:
                    raise ValueError("unexpected column register")
                text = text.replace(old, f"scratch[{new}]")
    return text


def middle_layout(text):
    start = text.index("template<int Stride>\nPAIR_INLINE int middle_slot")
    end = text.index("template<int Stride>\nPAIR_INLINE void store_middle", start)
    text = text[:start]+MIDDLE+"\n"+text[end:]
    for before, after in (
        ("    const int base = middle_slot<Stride>(lane,mask);\n", ""),
        ("scratch[(base^i)>>2]", "scratch[vector_slot(lane,i,mask)]"),
        ("const int address = base^middle_slot<Stride>(0,i);",
         "const auto addr = scalar_slot<Stride>(lane,i,mask);"),
        ("scratch[address>>2].v[address&3]", "scratch[addr.group].v[addr.cell]"),
    ):
        if text.count(before) != 2:
            raise ValueError("unexpected middle transpose")
        text = text.replace(before, after)
    return _replace(text, "TileWord scratch[1024]", "TileWord scratch[1088]")


def layout(source, *, columns=True, middle=True):
    """Select whole changes independently in a probe or combined sustained layout."""
    namespace = "oct_detail" if "namespace oct_detail {" in source else "detail"
    start = source.index(f"namespace {namespace} {{")
    end = source.index("} // namespace "+namespace, start)
    text = source[start:end]
    if columns:
        text = column_layout(text)
    if middle:
        text = middle_layout(text)
    return source[:start]+text+source[end:]


# Compile the same address helpers as the device code. The independent check
# below describes the original logical transfers without using these helpers.
HOST = """
#include <cstdio>
#define PAIR_INLINE inline
inline void record(int p) {
    unsigned short value = p;
    if (p!=value || std::fwrite(&value,sizeof(value),1,stdout)!=1) throw p;
}
"""
ENUMERATE = """
template<bool Inverse>
void column_addresses() {
    for (int lane=0; lane<512; ++lane)
        for (int i=0; i<16; ++i)
            record(outside_word<Inverse>(lane,column_lane(lane),i));
    for (int lane=0; lane<512; ++lane)
        for (int i=0; i<16; ++i) record(inside_word(lane,i));
}

template<int Stride>
void side(int direction) {
    for (int lane=0; lane<256; ++lane) {
        const int group = lane/Stride;
        int mask = 0;
        if (direction==1) mask = Stride==1 ? (group&2)*4 : forward_mask(group);
        if (direction==2 && Stride!=1) mask = inverse_mask(group);
        for (int i=0; i<16; ++i) {
            if constexpr (Stride==16)
                record(4*vector_slot(lane,i&~3,mask)+(i&3));
            else {
                const auto p = scalar_slot<Stride>(lane,i,mask);
                record(4*p.group+p.cell);
            }
        }
    }
}

int main() {
    column_addresses<false>();
    column_addresses<true>();
    side<256>(0); side<16>(1);
    side<16>(0);  side<1>(1);
    side<1>(2);   side<16>(0);
    side<16>(2);  side<256>(0);
}
"""


def positions(folder, source):
    helpers = []
    for name in ("forward_mask", "inverse_mask", "column_lane", "outer_lane"):
        start = source.index("PAIR_INLINE int "+name+"(")
        helpers.append(source[start:source.index("}", start)+1])
    program = HOST+"\n".join(helpers)+COLUMN+MIDDLE+ENUMERATE
    binary = folder/"positions"
    run(["clang++", "-std=c++17", "-O1", "-x", "c++", "-", "-o", binary],
        input=program, text=True, check=True, timeout=15)
    return array("H", run([binary], capture_output=True, check=True, timeout=5).stdout)


def check_addresses(values):
    addresses = iter(values)
    groups = 0

    def side(stride, direction, lanes):
        nonlocal groups
        vector = lanes==256 and stride==16
        size = 4 if vector else 1
        slots = 8192 if lanes==512 else 4352
        table = []
        owner = {}
        for lane in range(lanes):
            logical = lane
            if stride==256 and lanes==512:
                if bool(lane&16) != bool(lane&256):
                    logical ^= 272
            if stride==256 and lanes==256:
                logical = outer_lane(lane)
            group, col = divmod(logical, stride)
            forward = 4*(group&3)
            inverse = 8*(group&1)
            if stride==1:
                forward, inverse = 4*(group&2), 0
            mask = {"plain": 0, "split": forward, "join": inverse}[direction]
            row = [next(addresses) for _ in range(16)]
            for i, address in enumerate(row):
                raw = (group*16+(i^mask))*stride+col
                assert 0 <= address < slots and address not in owner
                assert address == (row[i//size*size]//size*size)+i%size
                owner[address] = raw, lane
            table.append(row)
        assert {raw for raw, _ in owner.values()} == set(range(lanes*16))
        for first in range(0, lanes, 32//size):
            for i in range(0, 16, size):
                banks = {p%32 for row in table[first:first+32//size] for p in row[i:i+size]}
                assert len(banks)==32
                groups += 1
        return owner

    for direction in ("split", "join"):
        outer = side(256, "plain", 512)
        inner = side(16, direction, 512)
        for p, (raw, _) in outer.items():
            assert raw == inner[p][0]
    previous = None
    for left, right in ((256,16), (16,1), (1,16), (16,256)):
        put = side(left, "plain" if left>right else "join", 256)
        get = side(right, "split" if left>right else "plain", 256)
        for p, (raw, writer) in put.items():
            expected, reader = get[p]
            assert raw == expected
            if min(left, right)==1:
                assert writer//32 == reader//32
            if previous is not None:
                assert writer == previous[p][1]
        previous = get
    assert groups==2048 and next(addresses, None) is None


def compiler(folder):
    data = Trial.payload()
    for name, content in data.items():
        (folder/name).write_text(content)
    (folder/"cuda_runtime.h").write_text(RUNTIME+WARP+EXTRA)
    (folder/"cooperative_groups.h").write_text(STUB)
    name = "gfn_pair_transform.cuh"
    source = data[name]
    values = positions(folder, source)
    check_addresses(values)
    for pos in (0, 16384, 32768, 65535):
        values[pos] ^= 1
        try:
            check_addresses(values)
        except AssertionError:
            pass
        else:
            raise AssertionError("unnoticed corrupted scratch address")
        values[pos] ^= 1
    print("Checked 32,768 logical transfers, 2,048 bank groups and four corruptions")
    traffic = {}
    totals = []
    for label, text in (("original",source), ("additive",layout(source))):
        (folder/name).write_text(text)
        counts = {}
        for kernel, body, ops in kernel_bodies(folder, UNIT):
            if "pipeline" in kernel:
                role = "ring"+kernel.split("ILi")[1][0]
            elif "middle" in kernel:
                role = "middle"
            elif "columns" in kernel:
                role = "inverse" if "ILb1E" in kernel else "forward"
            else:
                continue
            counts[role] = sum(ops.values())
            accesses = {k: v for k, v in ops.items() if k.startswith(("ld.", "st.", "bar.", "shfl."))}
            assert traffic.setdefault(role, accesses) == accesses
            if role=="middle":
                live_profile(body, counts[role])
        assert set(counts)=={"forward", "inverse", "middle", "ring1", "ring3"}
        total = 8257*256*770+11*131072*sum(counts[k] for k in ("forward", "inverse", "middle"))
        totals.append(total)
        print(label, counts, "ordinary static work", total)
    print("Ordinary virtual reduction %", 100*(1-totals[1]/totals[0]))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable address checks")
    with TemporaryDirectory() as tmp:
        compiler(Path(tmp))
