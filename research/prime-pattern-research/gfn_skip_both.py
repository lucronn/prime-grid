"""Carry-side products on the regular inverse and optionally the next forward split."""

from argparse import ArgumentParser
from pathlib import Path
from tempfile import TemporaryDirectory

import gfn_skip_front as front
from gfn_five_sources import _replace
from gfn_skip_scale_native import POINTS, fingerprint, stage


def columns(source):
    start = source.index("PAIR_INLINE void ring_columns(")
    old = "        x = column_run<true,1,1>(x,q,table,1+8*(first-2)+(lane&7));"
    unscaled = "\n".join(f"            back_pair(x.r{j},x.r{j+8});" for j in range(8))
    body = "        if constexpr (Held) {\n    "+old+"\n        } else {\n"+unscaled+"\n        }"
    source = source[:start]+_replace(source[start:],old,body)
    marker = "template<bool Inverse, int Base>\nPAIR_INLINE ColumnWords layer0("
    return _replace(source, marker, """PAIR_INLINE void back_pair(S& a, S& b) {
    const S x = a, y = b;
    a = S(U(x)+U(y));
    b = S(U(y)-U(x));
}

"""+marker)


def carry(source):
    marker = "template<bool Paired, int A>\nDITHER_STEP void lift_at"
    source = _replace(source,marker,"""template<bool Weighted>
DITHER_STEP S restore(S x, const oriented::Root* back, int j, U index, S q) {
    if constexpr (!Weighted) return x;
    const int slot = j<6 ? 8*j+(index&7) : 48+j-6;
    return oriented::times(x,back[slot],q);
}

template<bool Paired, int A, bool Weighted=false>
DITHER_STEP void lift_at""")
    source = _replace(source, "Lift& x, U index) {", "Lift& x, U index, const oriented::Root* back=nullptr) {")
    source = _replace(source, "u[j] = S(src[j*pitch+offset]);",
                      "u[j] = restore<Weighted>(S(src[j*pitch+offset]),back,j,index,plan.q[j]);")
    return _replace(source, "x.words[j] = S(src[(6+j)*pitch+offset]);",
                    "x.words[j] = restore<Weighted>(S(src[(6+j)*pitch+offset]),back,6+j,index,plan.q[6+j]);")


LOAD = """        const bool upper = first_row>=rows/2;
        const int half = 8*((first_row/16)&1);
        if (lane<16) {
            #pragma unroll
            for (int j=0; j<6; j+=2) {
                const auto pair = roots[j+lane/8].scaled[half+(lane&7)];
                a.back[8*j+lane] = upper ? pair.b : pair.a;
                a.identity[8*j+lane] = oriented::Root{1,0};
            }
        }
        if (lane<5) {
            const auto pair = roots[6+lane].scaled[half];
            a.back[48+lane] = upper ? pair.b : pair.a;
            a.identity[48+lane] = oriented::Root{1,0};
        }
"""


def pipeline(source, both):
    size = 13160 if both else 12736
    if not both:
        source = _replace(source, "int first_row, const uint8_t* parity) {",
                          "int first_row, const uint8_t* parity, const Bank* roots) {")
        source = _replace(source, "a.carry,first_row,parity);", "a.carry,first_row,parity,roots);")
    source = _replace(source, "    S edge[warps];",
                      "    S edge[warps];\n    oriented::Root back[53], identity[53];")
    source = _replace(source,f"sizeof(CarryStorage) == {size}",f"sizeof(CarryStorage) == {size+848}")
    source = _replace(source,"    if (lane < width) {\n","    if (lane < width) {\n        {\n"+LOAD+"        }\n")
    source = _replace(source,"dither_carry::lift_at<true,A>(held ?","dither_carry::lift_at<true,A,true>(held ?")
    return _replace(source,"held ? index : local,x,index);",
                    "held ? index : local,x,index,held ? a.identity : a.back);")


def sources(arm,point):
    assert arm in ("both","middle")
    both = arm == "both"
    data = front.sources("front" if both else "late",point)
    if not both:
        data[front.KERNEL] = _replace(data[front.KERNEL],"#include <stdint.h>",
                                      '#include <stdint.h>\n#include "gfn_oriented.cuh"')
    data[front.KERNEL] = carry(data[front.KERNEL])
    data[front.LAYOUT] = columns(data[front.LAYOUT])
    data[front.RING] = pipeline(data[front.RING],both)
    return data


# To recover the original sum or difference independently, choose the first
# input zero. Either output of the old join then has the requested raw word.
REFERENCE = """            Lift x;
            U input[fields];
            for (int j=0; j<fields; ++j) {
                U& raw = work[j*length+i];
                input[j] = raw;
                if (i%pitch < pitch-width) {
                    raw = random();
                    const int row = i/pitch;
                    const int start = 1+8*((row>>4)&1)+(i&7);
                    S a = 0, b = S(raw);
                    pair_transform::detail::column_pair<true,1,0,0>(
                        a,b,plan.q[j],&roots[j],start,oriented::Root{});
                    input[j] = U(row<rows/2 ? a : b);
                }
            }
            dc::lift_at<false,A>(input,parity.data(),1,0,x,i);"""


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("task", choices=("stage","rows"))
    cli.add_argument("--dir",type=Path)
    args = cli.parse_args()
    for arm in ("both","middle"):
        for point in POINTS:
            data = sources(arm, point)
            if args.task == "stage":
                if not args.dir:
                    cli.error("--dir required")
                folder = args.dir/f"{arm}_{point}"
                folder.mkdir(parents=True)
                stage(folder,data)
                print(folder.name,fingerprint(data))
            else:
                with TemporaryDirectory() as tmp:
                    front.rows(Path(tmp),point,data=data,inverse_reference=REFERENCE,forward=arm=="both")
