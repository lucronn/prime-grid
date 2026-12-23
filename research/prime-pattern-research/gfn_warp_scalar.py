"""Generate the same T4 register exchanges with statically named column words."""

from argparse import ArgumentParser
from pathlib import Path
from tempfile import TemporaryDirectory

from gfn_five_sources import _replace
import gfn_warp_exchange as warp


# Give the compiler a record with no dynamically addressable field. The
# middle pass already has a zero-byte stack frame and keeps its own run().
WORDS = """
struct ColumnWords {
    S r0,r1,r2,r3,r4,r5,r6,r7;
    S r8,r9,r10,r11,r12,r13,r14,r15;
};

template<bool Inverse, int Base, int Depth, int Group>
PAIR_INLINE void column_pair(S& a, S& b, S q, const Bank* table, int start) {
    constexpr int width = 1<<Depth;
    constexpr bool direct = Base>1 && Depth<2;
    constexpr bool swap = Depth>0 && (Group&1);
    constexpr bool reverse = (Group&2)!=0;
    constexpr bool mirrored = !direct && (Inverse ? !swap : reverse);
    const int ordinary = start+(width-1+Group)*Base;
    const int mirror = (2*width+1-Group)*Base-1-start;
    const Root w = load<Base,direct && Inverse>(table,mirrored ? mirror : ordinary,q);
    if constexpr (Inverse && direct) {
        const S sum = oriented::reduce(a+b,q);
        const S product = oriented::times(a-b,w,q);
        a = swap ? product : sum;
        b = swap ? sum : product;
    } else if constexpr (Inverse) {
        oriented::inverse<swap>(a,b,w,q);
    } else {
        oriented::forward<!direct && reverse>(a,b,w,q);
    }
}
"""


def scalar_runs():
    """Expand all register addresses without changing the signed root order."""
    lines = [WORDS]
    for depth in range(4):
        distance = 8 >> depth
        lines += ["template<bool Inverse, int Base>",
                  f"PAIR_INLINE ColumnWords layer{depth}(ColumnWords x, S q, const Bank* w, int start) {{"]
        for k in range(8):
            group, index = divmod(k, distance)
            first = group*2*distance+index
            lines.append(f"    column_pair<Inverse,Base,{depth},{group}>("
                         f"x.r{first},x.r{first+distance},q,w,start);")
        lines += ["    return x;", "}", ""]
    lines += ["template<bool Inverse, int Levels, int Base>",
              "PAIR_INLINE ColumnWords column_run(ColumnWords x, S q, const Bank* w, int start) {",
              "    static_assert(Levels==1 || Levels==4);",
              "    if constexpr (Levels==4 && Inverse) {"]
    for depth in (3, 2, 1):
        lines.append(f"        x = layer{depth}<Inverse,Base>(x,q,w,start);")
    lines += ["    }", "    x = layer0<Inverse,Base>(x,q,w,start);",
              "    if constexpr (Levels==4 && !Inverse) {"]
    for depth in (1, 2, 3):
        lines.append(f"        x = layer{depth}<Inverse,Base>(x,q,w,start);")
    lines += ["    }", "    return x;", "}", ""]
    return "\n".join(lines)


def scalar_exchange():
    """Name the eight outgoing and incoming registers for each direction."""
    lines = [warp.WINGS.split("template<bool Inverse>")[0], scalar_runs(),
             "template<bool Inverse>",
             "PAIR_INLINE ColumnWords exchange(ColumnWords x, int lane",
             "#if !defined(__CUDACC__) && !defined(__CUDA__)",
             "                                , ColumnWords partner",
             "#endif",
             ") {", "    const bool upper = lane & 16;", "    ColumnWords y;"]
    for inverse in (False, True):
        lines.append("    } else {" if inverse else "    if constexpr (!Inverse) {")
        for k in range(8):
            a, b = (2*k, 2*k+1) if inverse else (k, 8+(k ^ 2))
            lo, hi = (k, 8+(k ^ 4)) if inverse else (2*k, 2*k+1)
            lines += ["#if defined(__CUDACC__) || defined(__CUDA__)",
                      f"        const S in{k} = __shfl_xor_sync(0xffffffffu,upper ? x.r{a} : x.r{b},16);",
                      "#else",
                      f"        const S in{k} = upper ? partner.r{b} : partner.r{a};",
                      "#endif",
                      f"        y.r{lo} = upper ? in{k} : x.r{a};",
                      f"        y.r{hi} = upper ? x.r{b} : in{k};"]
    lines += ["    }", "    return y;", "}", ""]
    return "\n".join(lines)


def columns():
    """The only remaining memory addresses are global and shared tile offsets."""
    source = _replace(warp.COLUMNS, "S x[16], y[16];", "ColumnWords x, y;")
    source = source.replace("run<", "column_run<")
    lines = []
    for line in source.splitlines():
        statement = line.strip()
        if statement.startswith("#pragma unroll"):
            continue
        indent = line[:len(line)-len(line.lstrip())]
        if statement.startswith("for (int i=0; i<16; ++i)"):
            body = statement.split("++i) ", 1)[1]
            for i in range(16):
                expanded = body.replace("[i]", f".r{i}").replace("i*32", f"{i}*32").replace("(0,i)", f"(0,{i})")
                lines.append(indent+expanded)
        elif statement.startswith("column_run<"):
            target = statement.split(">(")[1][0]
            lines.append(indent+target+" = "+statement)
        elif statement.startswith("wings<"):
            lines.append(indent+("x = exchange<true>(y,lane);" if "<true>" in line
                                 else "y = exchange<false>(x,lane);"))
        else:
            lines.append(line)
    return "\n".join(lines)+"\n"


def layout():
    return warp.layout().replace(warp.WINGS, scalar_exchange()).replace(warp.COLUMNS, columns())


def host_source():
    """Use the same named arithmetic on each emulated lane and compare with the ordinary square."""
    source = warp.host_source()
    words = ", ".join(f"row[{i}]" for i in range(16))
    values = ", ".join(f"x.r{i}" for i in range(16))
    adapters = f"""
detail::ColumnWords unpack(const S* row) {{
    return {{{words}}};
}}

Lane pack(detail::ColumnWords x) {{
    return {{{values}}};
}}

template<bool Inverse, int Levels, int Base>
void scalar_run(S* row, S q, const Bank* w, int start) {{
    const auto x = detail::column_run<Inverse,Levels,Base>(unpack(row),q,w,start);
    const Lane recovered = pack(x);
    std::copy(recovered.begin(),recovered.end(),row);
}}
"""
    wrapper = _replace(warp.HOST_WINGS,
                       "detail::wings<Inverse>(original[logical].data(),x[logical].data(),lane,original[partner].data());",
                       "x[logical] = pack(detail::exchange<Inverse>(unpack(original[logical].data()),"
                       "lane,unpack(original[partner].data())));")
    start = source.index(warp.HOST_WINGS)
    end = source.index("void replay(", start)
    return (source[:start]+adapters+wrapper+
            source[start+len(warp.HOST_WINGS):end].replace("detail::run<", "scalar_run<")+source[end:])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--static", action="store_true")
    args = parser.parse_args()
    warp.addresses()
    with TemporaryDirectory() as tmp:
        if args.static:
            warp.compare(Path(tmp), layout)
        else:
            warp.check(Path(tmp), layout, host_source)
