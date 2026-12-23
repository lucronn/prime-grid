"""Generate column layouts for the direct carry and replay their transpose."""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

import gfn_skip_butterfly_scout as butterfly
import gfn_skip_direct as direct
import gfn_skip_stripe as stripe
from gfn_five_sources import _replace
from gfn_skip_signal import front, moved


PIN = "bd7ee8683ee5ab58d22abed4b0281994f5128866462b4597716f2d0f6f753f29"
# Columns specify shared layout, root packing, forward fusion and inverse fusion.
ARMS = {
    "add": ("scalar", False, False, False),
    "quad": ("vector", False, False, False),
    "roots": (None, True, False, False),
    "forward": (None, False, True, False),
    "inverse": (None, False, False, True),
    "joined": ("scalar", False, True, True),
    "packed": ("scalar", True, True, True),
    "wide": ("vector", True, True, True),
}

SCALAR = """
// The inner orientation is already included in the outer address.
PAIR_INLINE int inner_word(int lane, int digit) {
    const int base = (lane&15) | ((lane^(lane>>4))&16) | ((lane&480)<<4);
    return base+32*digit;
}

template<bool Inverse>
PAIR_INLINE int outer_word(int lane, int outer, int digit) {
    const int base = (lane&31) | ((outer&240)<<1) | ((lane&16)<<8);
    const int mask = Inverse ? inverse_mask(digit) : forward_mask(digit)^((lane&16)>>1);
    return (base^(mask<<5)^((digit&1)<<4))+512*(digit>>1);
}
"""

VECTOR = """
// Each group of eight lanes owns one sector from each of four different rows.
PAIR_INLINE int inner_lane(int lane) {
    return (lane&471) | ((lane&8)<<2) | ((lane&32)>>2);
}

PAIR_INLINE int outer_vector(int outer, int digit) {
    return (outer&15)+64*((outer>>4)&15)+1024*(outer>>8)+16*(digit>>2);
}

template<bool Inverse>
PAIR_INLINE int inner_vector(int inner, int digit) {
    const int group = inner>>4;
    const int mask = Inverse ? inverse_mask(group) : second_mask(32+group);
    const int base = (inner&15) | ((inner&192)>>2) | ((inner&256)<<2);
    return base+64*(digit^mask);
}
"""


def transpose(source, vector):
    """Use the new layout only in the cooperative body, including its held inverse."""
    marker = "template<bool Inverse>\n__global__ void __launch_bounds__(512,2) columns"
    source = _replace(source, marker, (VECTOR if vector else SCALAR)+"\n"+marker)
    start = source.index("template<bool Inverse, bool Held>\nPAIR_INLINE void ring_columns")
    end = source.index("__global__ void __launch_bounds__(256,3) middle", start)
    body = source[start:end]
    if vector:
        body = _replace(body, "S* scratch, U* flag", "TileWord* scratch, U* flag")
        body = _replace(body, "const int inside = lane%16+(lane/16)*4096;",
                        "const int inner = inner_lane(lane);\n    const int inside = inner%16+(inner/16)*4096;")
        body = _replace(body, "const int second = 32+lane/16;", "const int second = 32+inner/16;")
    for store, load, mask in ((256, 16, "second"), (16, 256, "inverse")):
        for op, stride in (("store", store), ("load", load)):
            outer = stride == 256
            base = "outer,0" if outer else f"lane,{mask}_mask(second)"
            old = [f"        const int {op} = column_slot<{stride}>({base});"]
            new = []
            for i in range(16):
                reg = ("y" if outer else "x")+f".r{i}"
                cell = f"scratch[{op}^slot<{stride}>(0,{i})]"
                old.append(f"        {cell} = {reg};" if op == "store" else f"        {reg} = {cell};")
                if vector and outer:
                    if i % 4:
                        continue
                    cell = f"scratch[outer_vector(outer,{i})]"
                    if op == "store":
                        values = ",".join(f"y.r{i+j}" for j in range(4))
                        new.append("        "+cell+" = TileWord{{"+values+"}};")
                    else:
                        new.append(f"        const TileWord v{i} = {cell};")
                        new.extend(f"        y.r{i+j} = v{i}.v[{j}];" for j in range(4))
                    continue
                if vector:
                    cell = f"scratch[inner_vector<Inverse>(inner,{i})].v[(inner>>4)&3]"
                elif outer:
                    cell = f"scratch[outer_word<Inverse>(lane,outer,{i})]"
                else:
                    cell = f"scratch[inner_word(lane,{i})]"
                new.append(f"        {cell} = {reg};" if op == "store" else f"        {reg} = {cell};")
            body = _replace(body, old[0]+"\n", "")
            body = _replace(body, "\n".join(old[1:]), "\n".join(new))
    return source[:start]+body+source[end:]


def sources(arm, point):
    data = direct.sources(direct.SELECTED, point)
    layout, packed, forward, inverse = ARMS[arm]
    source = data[front.LAYOUT]
    if layout:
        source = transpose(source, layout == "vector")
    if layout == "vector":
        data[front.RING] = _replace(data[front.RING], "S column[8192];",
                                    "pair_transform::detail::TileWord column[2048];")
    if forward:
        source = butterfly.install(source)
    if inverse:
        source = butterfly.inverse(source)
    if packed:
        source = stripe.install(source, vector=layout == "vector")
        if inverse:
            assert source.count("cross_inverse<") >= 8
    data[front.LAYOUT] = source
    return data


def stage(folder, arms, point):
    for arm in arms:
        data = sources(arm, point)
        path = folder/f"{arm}_{point}"
        path.mkdir(parents=True)
        moved.stage(path, data)
        print(path.name, moved.fingerprint(data))


def check_files(root):
    """Bind the two native builds to the exact selected sources and launch bodies."""
    from gfn_skip_bank_counts import audit
    from gfn_skip_scale_sass import EXIT

    pin = sha256()
    for point in moved.POINTS:
        folder = root/f"packed_{point}"
        step, exit_count = audit(folder)
        assert sum(step.visits) == 135_885_544 and exit_count == 150_850_245
        assert (folder/"exit.cu").read_text() == EXIT
        pin.update(moved.fingerprint(sources("packed", point)).encode())
        for name in ("square.cubin", "exit.cubin"):
            pin.update(sha256((folder/name).read_bytes()).digest())
    assert pin.hexdigest() == PIN
    print("Matched packed sources and native code", PIN)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable source and arithmetic checks")
    parser = ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--stage", type=Path)
    mode.add_argument("--join", action="store_true")
    parser.add_argument("--point", choices=moved.POINTS, default="one")
    parser.add_argument("arms", nargs="+", choices=ARMS)
    args = parser.parse_args()
    if args.stage:
        stage(args.stage, args.arms, args.point)
    else:
        from gfn_skip_signal_join import check

        for arm in args.arms:
            with TemporaryDirectory() as tmp:
                check(Path(tmp), arm, args.point, data=sources(arm, args.point), paired_reference=True)
