"""Verify the double-tour additive-address pilot from its archived T4 report."""

from argparse import ArgumentParser

from gfn_ring_address_t4 import Trial
from gfn_ring_rows_replay import replay


MANIFEST = "4b5c4c324e0d12585b7d6bdf8f95e853421cb2e61b78b59744e9800b564ac5ac"


def transforms(lines, native):
    for detail, middle_kib in (("6detail", 16), ("11warp_detail", 17)):
        for name, prefix, threads, kib in (
            ("forward", "7columnsILb0EE", 512, 32),
            ("inverse", "7columnsILb1EE", 512, 32),
            ("middle", "6middle", 256, middle_kib),
        ):
            symbol = "_ZN14pair_transform"+detail+prefix
            kernel, = [entry for entry in native if entry[0].startswith(symbol)]
            regs = int(kernel[4])
            shared = 1024*kib
            assert regs > 0 and f"{shared} bytes smem" in kernel[5]
            line = next(lines).split()
            assert line[:-1] == f"STANDALONE {name} 75 {regs} {shared} 0 {threads}".split()
            active = int(line[-1])
            block_regs = threads*((regs+7)//8)*8
            limit = min(1024//threads, 65536//shared, 65536//block_regs)
            assert (3 if threads == 256 else 2) <= active <= limit
            print(detail, name, "regs, shared bytes, blocks", regs, shared, active)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable verification assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("attempt")
    replay(parser.parse_args().attempt, Trial, MANIFEST, transforms)
