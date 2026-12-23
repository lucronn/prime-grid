"""Replay the 256-lane paired exit after the centered full-pitch square."""

from argparse import ArgumentParser
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import gfn_carry_mid_ptx as transforms
import gfn_skip_scale_native as native


ARMS = ("both", "ordinary")


def check(arm, point):
    # Build first because the candidate generator itself uses native.sources.
    data = transforms.sources(arm, point)
    print("Centered exit", arm, flush=True)
    with TemporaryDirectory() as tmp, patch.object(native, "sources", return_value=data) as staged:
        native.run_host(Path(tmp), point, "connected")
        staged.assert_called_once_with(point)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable source and arithmetic checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--arm", choices=ARMS)
    cli.add_argument("--point", choices=native.POINTS)
    args = cli.parse_args()
    for arm in ([args.arm] if args.arm else ARMS):
        for point in ([args.point] if args.point else native.POINTS):
            check(arm, point)
