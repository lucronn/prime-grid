"""Test a uniform inverse root table, with either wide or compact held storage."""

from argparse import ArgumentParser
from pathlib import Path
from tempfile import TemporaryDirectory

import gfn_skip_both as moved
import gfn_skip_both_join as join
import gfn_skip_front as front
from gfn_five_sources import _replace


ARMS = ("tap", "raw", "slot")


def indexed(ring):
    """Keep the weighted held tile but index one continuous shared array."""
    ring = _replace(ring, "back[53], identity[53]", "back[106]")
    ring = _replace(ring, "a.identity[8*j+lane]", "a.back[53+8*j+lane]")
    ring = _replace(ring, "a.identity[48+lane]", "a.back[101+lane]")
    return _replace(ring, "held ? a.identity : a.back", "a.back+53*int(held)")


def unweight(layout):
    """The final sum and oriented difference now also apply on tile 127."""
    first = layout.index("        if constexpr (Held) {", layout.index("void ring_columns("))
    pairs = layout.index("            back_pair(", first)
    end = layout.index("        }\n", pairs)
    assert layout[pairs:end].count("back_pair(") == 8
    return layout[:first]+layout[pairs:end].replace("            ", "        ")+layout[end+10:]


def bootstrap(ring, compact):
    ring = _replace(ring, "back[53], identity[53]", "back[53]")
    ring = _replace(ring, "sizeof(CarryStorage) == 14008", "sizeof(CarryStorage) == 13584")
    ring = _replace(ring, "                a.identity[8*j+lane] = oriented::Root{1,0};\n", "")
    ring = _replace(ring, "            a.identity[48+lane] = oriented::Root{1,0};\n", "")
    ring = _replace(ring, "held ? a.identity : a.back", "a.back")
    # The actual predecessor index supplies the row even for lanes 0 and 1,
    # which cross a 16-row block and sometimes a half or the negative wrap.
    source = "j*plane+(index/pitch)*width+(index%width)" if compact else "j*length+index"
    return _replace(ring, "        dither_carry::lift_at<true,A>(work,parity,length,index,x,index);",
                    f"""        constexpr auto plan = dither_carry::parameters<A>();
        U input[fields];
        const U row = index/pitch;
        #pragma unroll
        for (int j=0; j<fields; ++j) {{
            const U key = 8*((row/16)&1)+(j<6 ? index&7 : 0);
            const auto pair = roots[j].scaled[key];
            const auto root = row>=rows/2 ? pair.b : pair.a;
            input[j] = U(oriented::times(S(work[{source}]),root,plan.q[j]));
        }}
        dither_carry::lift_at<true,A>(input,parity,1,0,x,index);""")


def fourth_slot(ring):
    ring = _replace(ring, "constexpr int scratch_words = slots*fields*plane;",
                    """constexpr int scratch_words = (slots+1)*fields*plane;
__device__ __forceinline__ int tile_slot(int tile) {
    return tile==tiles-1 ? slots : tile%slots;
}""")
    ring = _replace(ring, "void advance(U* work,", "void advance(U*,")
    ring = _replace(ring, "    const bool held = tile == tiles-1;\n", "")
    ring = _replace(ring, """(held ? work : current,parity,
                                 held ? length : plane,held ? index : local,x,index,a.back);""",
                    "(current,parity,plane,local,x,index,a.back);")
    ring = _replace(ring, "pair_transform::detail::ring_columns<true,true>(last,last,bank,a.column);",
                    """U* held = scratch+(slots*fields+field)*plane+half;
                pair_transform::detail::ring_columns<true,false>(held,last,bank,a.column);""")
    ring = _replace(ring, "initialize<A>(work,draws", "initialize<A>(scratch+slots*fields*plane,draws")
    assert ring.count("(t%slots)") == 2
    return ring.replace("(t%slots)", "tile_slot(t)")


def sources(arm, point):
    assert arm in ARMS
    data = moved.sources("both", point)
    if arm == "tap":
        data[front.RING] = indexed(data[front.RING])
    else:
        data[front.LAYOUT] = unweight(data[front.LAYOUT])
        ring = bootstrap(data[front.RING], arm == "slot")
        data[front.RING] = fourth_slot(ring) if arm == "slot" else ring
    return data


def rows(folder, arm, point, data):
    reference = moved.REFERENCE
    test = (front.ROOT/"gfn_skip_scale_rows.cpp").read_text()
    if arm != "tap":
        reference = _replace(reference, "if (i%pitch < pitch-width) {", "{")
    if arm == "slot":
        # Build the last scratch tile from all predecessor rows, including
        # the row preceding this block. Advance also needs the raw final tile.
        test = _replace(test, "        CarryStorage storage{};", """        CarryStorage storage{};
        for (int k=-1; k<warps; ++k) {
            const int row = (first+k+rows)%rows;
            for (int j=0; j<fields; ++j)
                for (int col=width-2; col<width; ++col)
                    current[j*plane+row*width+col] = work[j*length+(row+1)*pitch-width+col];
        }""")
        test = _replace(test, "initialize<A>(work.get()", "initialize<A>(current.data()")
        test = _replace(test, "tile==tiles-1 ? 0u : ", "")
    front.rows(folder, point, data=data, inverse_reference=reference, test_source=test)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("task", choices=("stage", "rows", "join"))
    cli.add_argument("--dir", type=Path)
    cli.add_argument("--point", choices=moved.POINTS)
    cli.add_argument("--arm", choices=ARMS)
    args = cli.parse_args()
    for arm in ([args.arm] if args.arm else ARMS):
        for point in ([args.point] if args.point else moved.POINTS):
            data = sources(arm, point)
            print(arm, point, moved.fingerprint(data), flush=True)
            if args.task == "stage":
                if not args.dir:
                    cli.error("staging requires --dir")
                path = args.dir/f"{arm}_{point}"
                path.mkdir(parents=True)
                moved.stage(path, data)
            else:
                with TemporaryDirectory() as tmp:
                    if args.task == "rows":
                        rows(Path(tmp), arm, point, data)
                    else:
                        join.check(Path(tmp), arm, point, data=data)
