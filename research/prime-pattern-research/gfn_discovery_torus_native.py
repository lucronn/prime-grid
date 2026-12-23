"""Stage, compile and compare the parity square and its wrapping-arithmetic version."""

from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path
import re

import gfn_discovery_parity_native as native


ARMS = ("control", "wrapping", "mad", "sums", "subtract", "narrow")
MANIFESTS = {
    "wrapping": "92058fc1dacd76b0434195ef5101a8480f5facbad616d1957999fe3f42764a44",
    "mad": "d7001c418262d2520606613254da9013cc801dd94cd14efedfc8d97db3a8c5c5",
    "sums": "7c306fae65c3c78971323e33c444bb6cc2a3cbd36d7304148e9ecc333422c317",
    "subtract": "be0bf7a3e8659ba1a6cd7f818750a28e20c5d8a1810ae46b8607d0f9b994233e",
    "narrow": "1992b0c690be798facf72494a75076da1573dfde44cda202344cd3881d193fd6",
}
BINARIES = {
    "control": native.BINARIES["parity"],
    "wrapping": "46f2623f59122f9739ac12b3c21b9341436eb6b3dc885ba460ed54d5f6a8ebd1",
    "mad": "5064911a32c71d9bd5dfceb5b42c0fe81944624da06b3d679cb4ae91d2841219",
    "sums": "bba15d9e0ee78d2c5bed0c80aa86253c0d5f589edd63e6383d9cb19e39a2d411",
    "subtract": "6c0b17f3059e2ef5e09b5517d59a1183bb14d1e9c4b684dc65481f3aa7d915b6",
    "narrow": "e737d2a5c3a0b98d7068245456ca091755aafc02cb24fef4c548e0cc82636932",
}


def check_sources(root, *, stage=False):
    import gfn_t4
    from gfn_discovery_parity_t4 import Trial
    from gfn_discovery_torus_layout import rounded, wrapping_layout

    native.check_sources(root/"control", "parity", stage=stage)
    control = root/"control"/"parity"
    for arm in ARMS[1:]:
        folder = root/arm/"parity"
        if stage:
            folder.mkdir(parents=True)
        for name in Trial.files:
            source = (control/name).read_text()
            if name == rounded.LAYOUT:
                source = wrapping_layout(source, arm)
            if stage:
                (folder/name).write_text(source)
            assert (folder/name).read_bytes() == source.encode()
        hashes = gfn_t4.sources(folder, Trial.files)
        digest = sha256(json.dumps(hashes, sort_keys=True).encode()).hexdigest()
        print(arm, "files, manifest", len(hashes), digest)
        assert digest == MANIFESTS[arm]


def verify_image(folder, arm):
    return verify_digest(folder, BINARIES[arm])


def verify_digest(folder, expected):
    """Normalize only the build-specific tag in twelve internal symbol names."""
    raw = (folder/"square.cubin").read_bytes()
    pattern = rb"(_ZN62_GLOBAL__N__|_ZN60_INTERNAL_)([0-9a-f]{8})(?=_29_gfn_discovery_parity_trial_cu_)"
    tags = re.findall(pattern, raw)
    assert len(tags) == 12 and len({tag for _, tag in tags}) == 1
    assert sum(name == b"_ZN60_INTERNAL_" for name, _ in tags) == 1
    canonical = re.sub(pattern, lambda match: match[1]+b"dd0ee5e9", raw)
    assert sha256(canonical).hexdigest() == expected
    return sha256(raw).hexdigest()


def audit(root):
    from gfn_discovery_parity_work import percent, slice_work, trial_costs

    check_sources(root)
    tables = {}
    for arm in ARMS:
        folder = root/arm/"parity"
        code, times = native.inspect(folder, expected_digest=verify_image(folder, arm))
        table, costs = trial_costs(folder, code, times)
        tables[arm] = table
        for axis in ("visits", "spacing", "waits"):
            print(arm, axis, costs[1, axis])
    for length in (32, 33):
        for mode in ("separate", "sum", "peak"):
            before = slice_work(tables["control"], length, mode)
            for arm in ARMS[1:]:
                after = slice_work(tables[arm], length, mode)
                print(length, mode, arm, before, after, "saving %", percent(before, after))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all source and native checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("stage", "build", "audit"))
    parser.add_argument("root", type=Path)
    parser.add_argument("--toolkit", type=Path, default=Path("/var/tmp/gfn-cuda"))
    args = parser.parse_args()
    if args.action == "stage":
        check_sources(args.root, stage=True)
    elif args.action == "build":
        for arm in ARMS:
            print("Building", arm)
            native.build(args.root/arm, args.toolkit, arms=("parity",))
    else:
        audit(args.root)
