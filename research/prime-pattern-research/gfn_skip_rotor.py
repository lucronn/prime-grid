"""Reindex the 128 cooperative tiles with a fixed unsigned product and shift."""

from argparse import ArgumentParser
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory

import gfn_skip_held as held
import gfn_skip_held_map as ports
from gfn_five_sources import _replace


ARMS = ("three", "tip", "cycle", "flat")
THREE = 0x55555556
FOUR = 0xAAD60000


def packed(arm):
    return arm in ("cycle", "flat")


def sources(arm, point):
    assert arm in ARMS
    fourth = packed(arm)
    data = held.sources("slot" if fourth else "raw", point)
    ring = data[held.front.RING]
    if fourth:
        ring = _replace(ring, "    return tile==tiles-1 ? slots : tile%slots;",
                        f"    return (unsigned(tile)*{FOUR:#x}u)>>30;")
    else:
        allocation = "constexpr int scratch_words = slots*fields*plane;"
        ring = _replace(ring, allocation, allocation+f"""
__device__ __forceinline__ int tile_slot(int tile) {{
    return (unsigned(tile)*{THREE:#x}u)>>30;
}}""")
        assert ring.count("(t%slots)") == 2
        ring = ring.replace("(t%slots)", "tile_slot(t)")
    ring = _replace(ring, "(epoch%slots)", "tile_slot(epoch)")
    if arm in ("tip", "flat"):
        ring = _replace(ring, "x,h,previous,current,next,plane,index,local,a.front",
                        "x,h,previous,current+local,next,plane,index,0,a.front")
    if arm == "flat":
        ring = _replace(ring, "current,parity,plane,local,x,index,a.back",
                        "current+local,parity,plane,0,x,index,a.back")
    data[held.front.RING] = ring
    return data


def trace():
    """Check the low-product identities and the exact four-slot C++ dispatch."""
    for t in range(128):
        high = ((t*THREE) & 0xffffffff) >> 30
        assert high == t % 3
        rotated = ((t*FOUR) & 0xffffffff) >> 30
        assert rotated == (3 if t == 127 else (-t) % 3)
    # Keeping the slot map intact up to 126 is insufficient for the drain.
    for coefficient in (0xAAD40000, 0xAAD80000, THREE):
        wrong = [t for t in range(128)
                 if (t*coefficient >> 30) & 3 != (3 if t == 127 else (-t) % 3)]
        assert wrong
        print(hex(coefficient), "first wrong tile", wrong[0])

    reference = Counter()
    ports.schedule(trace=reference)
    expected = Counter()
    for (epoch, block, kind, source, offset), count in reference.items():
        old, local = divmod(offset, 11*ports.PLANE)
        destination = (0, 2, 1, 3)[old]*11*ports.PLANE+local
        expected[epoch, block, kind, source, destination] += count
    assert len(expected) == expected.total() == 9760
    for point in held.moved.POINTS:
        data = sources("flat", point)
        ring = data[held.front.RING]
        assert ports.generated_trace(ring) == expected
        alternate = ring.replace(hex(FOUR), "0xaad40000")
        assert ports.generated_trace(alternate) != expected
        print(point, expected.total(), "correct port records and damaged last slot detected")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable the physical checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("task", choices=("stage", "trace", "rows", "join"))
    cli.add_argument("--dir", type=Path)
    cli.add_argument("--arm", choices=ARMS)
    cli.add_argument("--point", choices=held.moved.POINTS)
    args = cli.parse_args()
    if args.task == "trace":
        trace()
    else:
        for arm in ([args.arm] if args.arm else ARMS):
            for point in ([args.point] if args.point else held.moved.POINTS):
                data = sources(arm, point)
                print(arm, point, held.moved.fingerprint(data), flush=True)
                if args.task == "stage":
                    if not args.dir:
                        cli.error("staging requires --dir")
                    folder = args.dir/f"{arm}_{point}"
                    folder.mkdir(parents=True)
                    held.moved.stage(folder, data)
                else:
                    with TemporaryDirectory() as tmp:
                        if args.task == "rows":
                            held.rows(Path(tmp), "slot" if packed(arm) else "raw", point, data)
                        else:
                            held.join.check(Path(tmp), arm, point, data=data)
