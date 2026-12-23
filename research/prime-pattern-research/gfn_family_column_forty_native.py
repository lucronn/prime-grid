"""Build a fixed-field resident schedule keeping its cooperative K control intact."""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

from gfn_family_column_base import SIGNATURE, transform
from gfn_family_column_pairs import DISPATCH, TRANSFORM, UNIT, dispatch as pair_dispatch, sources
from gfn_five_sources import _replace


STORAGE = """struct Staged {
    S column[8192];
    union {
        S narrow[4096];
        CarryStorage carry;
    };
    Compact bank;
};
static_assert(offsetof(Staged,carry)==32768 && offsetof(Staged,bank)==49152);
static_assert(sizeof(Staged)==53520 && sizeof(Staged)<=shared_bytes);
"""

NARROW = """
OCTET_INLINE void narrow(U* addr, Staged& a, int physical) {
    using folded_transform::detail::narrow_phase;
    const int lane = physical ^ ((physical&8)*53);
    const S q = a.bank.first[0].value;
    narrow_phase<true,true,false>(addr,addr,&a.bank,q,a.narrow,lane);
    asm volatile("barrier.sync 3, 256;" ::: "memory");
    narrow_phase<false,true,false>(addr,addr,&a.bank,q,a.narrow,lane);
}
"""

OWNERS = """
    const int field = id<12 ? (id&3) : 1+(id>>2);
    const int side = id<8 ? 0 : (id<12 ? 1 : id&1);
    const bool inverse = id<4 || (id>=12 && !(id&2));
"""

DISPATCH_LOOP = """
    Staged& a = staged[0];
    if (lane<320)
        folded_transform::copy_vector(a.bank,roots[field],lane);
    __syncthreads();
    S edge_slope = 0;
    #pragma unroll 1
    for (int e=0; e<130; ++e) {
        if (e) grid.sync();
        if (lane<512) {
            const int start = field*plane + 16*side;
            if (e==0 || (inverse && e<127)) {
                const int tile = inverse ? e : 127;
                U* addr = work + start + tile*(fields*plane);
                column<true>({addr,&a.bank,2},a.column,lane);
            } else if (!inverse && e>=2) {
                U* addr = work + start + (e-2)*(fields*plane);
                column<false>({addr,&a.bank,1},a.column,lane);
            }
        } else if (id<8) {
            if (lane<768 && e<127) {
                const int start = field*plane + 16 + 2*(id&4);
                narrow(work + start + e*(fields*plane),a,lane-512);
            }
        } else if (e>0 && e<=128) {
            const int first = first_row(id);
            if (e==1)
                initialize<A>(work,draws,a.carry,first,edge_slope,parity);
            advance<A>(work,draws,a.carry,first,e-1,edge_slope,parity,next);
        }
    }
"""


def transpose(header):
    start = header.index(SIGNATURE)
    end = header.index("\n}", start)+2
    code = _replace(header[start:end], "void column_phase(", "void narrow_phase(")
    for operation in ("store", "load"):
        for stride in (16, 256):
            first = code.index(f"const int {operation} = column_slot<{stride}>")
            stop = code.index(";", first)
            base = code[first:stop].split(" = ")[1]
            new = f"const int {operation} = ({base}&2047) | ((lane&256)<<3);"
            if stride == 256:
                new = new.replace("((lane&256)", "((outer&256)")
            code = code[:first]+new+code[stop+1:]
            for digit in range(16):
                address = f"{operation}^slot<{stride}>(0,{digit})"
                delta = digit*stride
                code = _replace(code, address, f"{operation}^{(delta ^ (delta >> 4)) & 2047}")
    code = _replace(code, "static_assert(Inverse || !Held);", "static_assert(Inverse && !Held);")
    return header[:end]+"\n\n"+code+header[end:]


def dispatch(header):
    begin = header.index("namespace resident {")
    start = header.index("struct Staged {", begin)
    stop = header.index("struct Column {", start)
    header = header[:start]+STORAGE+"\n"+header[stop:]
    start = header.index("OCTET_INLINE Column decode", begin)
    stop = header.index("OCTET_INLINE int first_row", start)
    header = header[:start]+header[stop:]
    pos = header.index("template<int A>", begin)
    header = header[:pos]+NARROW+"\n"+header[pos:]
    pos = header.index("    if (lane<640)", begin)
    end = header.index("\n}", pos)
    return header[:pos]+OWNERS+DISPATCH_LOOP+header[end:]


def variant(data, mode):
    data = data.copy()
    data[TRANSFORM] = transpose(data[TRANSFORM])
    header = dispatch(data[DISPATCH])
    if mode in ("paired", "offset"):
        data[TRANSFORM] = transform(data[TRANSFORM], "BP")
        header = pair_dispatch(header, "P", "folded_transform")
    if mode == "offset":
        for tile in ("tile", "(e-2)", "e"):
            expression = f"start + {tile}*(fields*plane)"
            header = _replace(header, f"work + {expression}", f"work + U({expression})")
    data[DISPATCH] = header
    return data


def stage(root, write, mode="fixed", case="484"):
    from gfn_discovery_parity_extremes import setup
    from gfn_dither_columns_ptx import kernel_bodies

    data = next(data for plan, arm, _, data in sources() if (plan, arm) == (case, "S"))
    data = variant(data, mode)
    folder = root/f"{case}_{mode}"
    if write:
        folder.mkdir(parents=True)
    digest = sha256()
    for name, body in sorted(data.items()):
        path = folder/name
        if write:
            path.write_text(body)
        assert path.read_bytes() == body.encode()
        digest.update(f"{name} {sha256(body.encode()).hexdigest()}\n".encode())
    print("Source digest", digest.hexdigest())
    if write:
        with TemporaryDirectory() as tmp:
            work = Path(tmp)
            setup(work, data)
            records = list(kernel_bodies(work, f"#include <{UNIT}>\n"))
            assert len(records) == 4
            for symbol, body, ops in records:
                if "resident" in symbol:
                    assert ops["ld.const.b32"] == 0 and ops["bar.sync"] == 2
                    assert body.count("barrier.sync 1, 512;") == 2
                    assert body.count("barrier.sync 2, 512;") == 1
                    assert body.count("barrier.sync 3, 256;") == 1
                    assert ops["shfl.sync.bfly.b32"] == 24
                    assert ops["ld.global.b8"] == 4 and ops["st.global.b8"] == 1
                print(symbol.split("EEEv")[0], ops.total())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable verification assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("stage", "check"))
    parser.add_argument("root", type=Path)
    parser.add_argument("--mode", choices=("fixed", "paired", "offset"), default="fixed")
    parser.add_argument("--case", choices=("484", "below", "above"), default="484")
    args = parser.parse_args()
    stage(args.root, args.action == "stage", args.mode, args.case)
