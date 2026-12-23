"""Stage the cooperative inverse and forward passes with alternating owners."""

from argparse import ArgumentParser
from pathlib import Path

import gfn_skip_signal as signal
from gfn_five_sources import _replace


PIN = "eac4fdc4d49fbf5ac4d855b5578fc1aa69fb204a55328ac36fbd51d4b86dac6f"


def columns(layout):
    """Keep the original flat transpose and install only the generation helpers."""
    return _replace(layout, signal.COLUMN, signal.HELPERS+signal.COLUMN)


def sources(arm, point):
    return signal.pipeline(arm, point, columns, Path(__file__).with_suffix(".cuh"))


def check_files(root):
    assert signal.native_digest(root, sources) == PIN
    print("Relay sources and native binaries", PIN)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable relay checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("root", type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    if args.check:
        check_files(args.root)
    else:
        signal.stage(args.root, generate=sources)
