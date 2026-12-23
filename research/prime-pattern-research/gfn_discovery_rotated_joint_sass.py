"""Compare pinned sm_75 joint-scan builds with both forms of the unrotated control."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from pathlib import Path

from gfn_discovery import MIXED, PLAIN
from gfn_discovery_rotated_joint import MODES, stage
from gfn_discovery_rotated_native import sources as original
from gfn_discovery_rotated_sass import inspect, interval


IMAGES = {
    "tree_high": "a224c828b54493d781a3ff3856bd709dbad6f512816d31b4525814abf2985fe0",
    "serial_high": "c910712f689fb3ca5749b78b180b5dbebd4fbeb35be258a757e617e5855bdc6d",
    "anchor_high": "1009752c671c838f886dc2a27b72f8a353b457d0181222eab2183c60a058e01a",
    "wide_high": "a448afd10cfa960c3ac6f1f5dea2649bc0a3068226609e53c1f82b2e3964a481",
    "separate_high": "4b5c13f97d1e09abc7835295fd0ce353ecbb07b2d13fd5bf8ff10c6d7af64daa",
    "separate_wide_high": "b1472e59299cc05d911ea4d19b6a3dfc8c4b09fd752b2da3431a53cf9c5ddd47",
    "staged_high": "64f5061a7e46c45b7208cc54ef4a7ef23d3fca13559c5cd28c01b37f0954ca3a",
    "narrow_high": "908992f6591ef1d1403ec7b1156352cb6f6bb3034abcec38bc9daf68c0f3c6b8",
    "compact_high": "f47070ce4938d301e50fc74172d863e6dcaf7b69b4a91e6d2860c246ecfa170d",
    "negate_high": "827143dea5a55867bbaab244faa995f112d4692f686254918ccb2fc28f88cc09",
    "both_high": "87aa09e7ee5cfacf7459024943bf1d2aa890e242ae784c803d4ffda8c9274cf4",
    "both_low": "2535ca06a7dcd348f0294e79839e0bceef5069a86dee00b2af33d2876772bb15",
    "negate_low": "ed1c61cf69cbecb02ed99299421dbf1f4d07851669773de074802260d2646fc7",
    "control_low": "c47f1b5c38f3955ba1966c09bdcc244c5ba751a3151929e908a3ee512e6135bc",
}


def compare(reference, trial):
    return tuple(round(100*(b-a)/a, 6) for a, b in zip(reference, trial, strict=True))


def audit(reference, roots):
    for name, text in original("reference", 0).items():
        assert (reference/name).read_bytes() == text.encode()
    with redirect_stdout(None):
        base = inspect(reference, "reference")
    profiles = {}
    for name, digest in IMAGES.items():
        mode, endpoint = name.rsplit("_", 1)
        root, = [directory for directory in roots if (directory/name).is_dir()]
        with redirect_stdout(None):
            stage(root, [mode], endpoint, False)
            cost = inspect(root/name, "reference" if mode == "control" else mode, expected_hash=digest)
        assert profiles.setdefault(mode, cost) == cost
    assert profiles.keys() == set(MODES)
    print("Overhead %, visits, spacing, waits, LDG visits, logical LDG bytes")
    for length in (PLAIN, MIXED):
        control = interval(base, length)
        matched = interval(profiles["control"], length)
        print("Reference, length, totals", length, control)
        for mode in MODES:
            current = interval(profiles[mode], length)
            print(mode, compare(control, current))
        best = interval(profiles["both"], length)
        print("Matched control", matched)
        print("Combined, totals and % vs matched", best, compare(matched, best))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable compiler and image checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("reference", type=Path)
    cli.add_argument("builds", type=Path, nargs="+")
    args = cli.parse_args()
    audit(args.reference, args.builds)
