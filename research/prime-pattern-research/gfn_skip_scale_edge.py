"""Keep the packed pipeline's correction on the final lane of each shared row."""

from argparse import ArgumentParser
from pathlib import Path

import gfn_skip_scale_native as native
import gfn_skip_scale_ports as ports
from gfn_five_sources import _replace


def sources(point, *, scaled):
    data = ports.sources(point, scaled=scaled)
    key = native.ring.HEADER
    source = data[key]
    name = "edge" if scaled else "edge_slope"
    value = "h" if scaled else "s.hi"
    slot = "edge[warp]" if scaled else "hi[width+warp]"
    # The first warp already initializes each shared slot. The named
    # barrier publishes it, and lane 31 alone uses it across tile epochs.
    source = _replace(source, "    S edge = 0;\n", "")
    start = source.index("                    edge = state.")
    source = source[:start]+source[source.index("\n", start)+1:]
    source = _replace(source, "t,parity,next,edge);", "t,parity,next);")
    source = _replace(source, f"uint8_t* next, S& {name})", "uint8_t* next)")
    source = _replace(source, f"col == 31 ? {name} :", f"col == 31 ? a.{slot} :")
    source = _replace(source, f"    {name} = {value};", f"    if (col == 31) a.{slot} = {value};")
    data[key] = source
    return data


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("folder", type=Path)
    args = cli.parse_args()
    for scaled in (False, True):
        for point in native.POINTS:
            arm = "packed" if scaled else "control"
            path = args.folder/f"{arm}_{point}"
            path.mkdir(parents=True)
            data = sources(point, scaled=scaled)
            native.stage(path, data)
            print(path.name, native.fingerprint(data))
