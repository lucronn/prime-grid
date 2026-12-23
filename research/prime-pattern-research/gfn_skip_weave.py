"""Reduce the number of address bases in 32-column scratch storage."""

from argparse import ArgumentParser
from pathlib import Path
from tempfile import TemporaryDirectory

import gfn_skip_signal as signal
from gfn_five_sources import _replace


ARMS = ("inverse", "forward")
PIN = "109440f197cc251d31030ba7e9fa168c0af95363f9f1cdb86fd929a17cba014b"


def digit(i):
    return i ^ (5 if i & 2 else 0)


def transfers(arm, load):
    """One base on the wide side. One or two on the permuted narrow side."""
    split = (arm == "inverse") == load
    lines = []
    name = "in" if load else "out"
    start = "const U* in" if load else "U* out"
    pointer = "src" if load else "dst"
    pitch = "input_pitch" if load else "output_pitch"
    narrow = "!Inverse" if load else "Inverse"
    for base in ((0, 2) if split else (0,)):
        offset = f"+({base}^(2*(first-2)))*32*{pitch}" if split else ""
        lines.append(f"    {start}{base} = {pointer}+({narrow} ? outside{offset} : inside);")
    for i in range(16):
        base = (i & 2) if split else 0
        address = f"{name}{base}[({narrow} ? {digit(i)-base} : {i})*32*{pitch}]"
        if load:
            lines.append(f"    x.r{i} = S({address});")
        else:
            lines.append(f"    {address} = U(x.r{i});")
    return "\n".join(lines)+"\n"


def columns(layout, arm):
    start = layout.index(signal.COLUMN)
    stop = layout.index(signal.MIDDLE, start)
    body = layout[start:stop]
    body = _replace(body, "static_assert(Inverse || !Held);", "static_assert(!Held);")
    first = body.index("    const U* in0 =")
    compute = body.index("    if constexpr (!Inverse) {", first)
    last = body.index("    U* out0 =", compute)
    assert body[first:compute].count(" = S(in") == 16 and body[last:].count("] = U(x.r") == 16
    assert body.endswith("}\n\n")
    body = body[:first]+transfers(arm, True)+body[compute:last]+transfers(arm, False)+"}\n\n"
    return layout[:start]+body+layout[stop:]


def permute(data, arm, layout, header):
    assert arm in ARMS
    data[layout] = columns(data[layout], arm)
    ring = data[header]
    high = 5 if arm == "inverse" else 7
    mapper = f"""// Apply g to the high four bits, then translate the upper half.
__device__ __forceinline__ int scratch_row(int row) {{
    return row ^ ((row&64)>>1)*5 ^ ((row&16)<<1)*{high};
}}

"""
    entry = "template<int A>\n__device__ __forceinline__ void initialize("
    ring = _replace(ring, entry, mapper+entry)
    ring = _replace(ring, "work[j*plane+(index/pitch)*width+(index%width)]",
                    "work[j*plane+scratch_row(index/pitch)*width+(index%width)]")
    ring = _replace(ring, "const int local = row*width+col;",
                    "const int local = scratch_row(row)*width+col;")
    data[header] = ring


def sources(arm, point):
    data = signal.sources("separate", point)
    permute(data, arm, signal.front.LAYOUT, signal.front.RING)
    return data


def check_files(root):
    assert signal.native_digest(root, sources, ARMS) == PIN
    print("Permuted scratch sources and native binaries", PIN)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable permutation checks")
    cli = ArgumentParser(description=__doc__)
    mode = cli.add_mutually_exclusive_group(required=True)
    mode.add_argument("--stage", type=Path)
    mode.add_argument("--check", type=Path)
    mode.add_argument("--join", choices=ARMS)
    args = cli.parse_args()
    if args.stage:
        signal.stage(args.stage, ARMS, sources)
    elif args.check:
        check_files(args.check)
    else:
        from gfn_skip_signal_join import check

        for point in signal.moved.POINTS:
            with TemporaryDirectory() as tmp:
                check(Path(tmp), args.join, point, data=sources(args.join, point))
