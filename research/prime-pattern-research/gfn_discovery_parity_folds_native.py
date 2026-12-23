"""Build matched baseline and odd high projection kernels offline for both bases."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from pathlib import Path

import gfn_discovery_parity_native as native


SOURCES = {
    "484": native.MANIFESTS["parity"],
    "484P": "44ce330b7d4b123e0ee9b30a4bb4ab8c1a6770c8230496f579364c009d0311c4",
    "538": "608f778c68f647cde889708548c3aa5ee76d6d42600448e7ea07975428b7964a",
    "538P": "2217495be5a99eb2380a93d9a687ed50d61e890c79dc686011d87919212a53a2",
}
BINARIES = {
    "484": native.BINARIES["parity"],
    "484P": "d644be4f21db82f791340f20ae4031f18e4214bc824cbe42d057c0a75f45a45e",
    "538": "b38eab761e7eaaa5f861c6965ac2f39a16a4b9be2e33d0ce75efd212d7e6eff7",
    "538P": "0b72d4d1f8a80f26521257171aa9569bcd73ec808dfd44f7e368c59b780c3cb3",
}


def stage(root, write):
    import gfn_discovery_ordinary as ordinary
    import gfn_discovery_ordinary_t4 as hardware
    import gfn_discovery_match_t4 as match
    import gfn_discovery_parity_t4 as first
    from gfn_discovery_parity_folds import parity, variant

    first_data = first.Trial.payload()
    assert match.manifest(first_data) == native.MANIFESTS["parity"]
    for p in (parity.plan(), ordinary.plan()):
        base = parity.sources(p)
        if p.d == 484:
            data = first_data.copy()
            assert all(data[k] == v for k, v in base.items() if k != "square.cu")
        else:
            data = {k: v for k, v in base.items() if k != "square.cu"}
            data[first.SEGMENT] = first_data[first.SEGMENT]
            data[hardware.CONSTANTS] = ordinary.constants()
            data["parity_schedule.h"] = ordinary.schedule()
            data[first.UNIT] = hardware.prepare(match.prepare(first_data[first.UNIT])) + """
int main() {
    prepare_warm();
    free_buffers();
}
"""
        for suffix in ("", "P"):
            name = str(p.d)+suffix
            folder = root/name/"parity"
            if suffix:
                changed = variant(base, p, suffix)
                for key in (parity.kernel.CARRY, parity.kernel.PLAN):
                    assert changed[key] != data[key]
                    data[key] = changed[key]
            if write:
                folder.mkdir(parents=True)
            for key, value in data.items():
                if write:
                    (folder/key).write_text(value)
                assert (folder/key).read_bytes() == value.encode()
            digest = match.manifest(data)
            assert digest == SOURCES[name]
            print(name, "source digest", digest)


def audit(root):
    from gfn_discovery_parity_work import percent, slice_work, trial_costs
    from gfn_discovery_torus_native import verify_digest

    stage(root, False)
    tables = {}
    for case, expected in BINARIES.items():
        folder = root/case/"parity"
        digest = verify_digest(folder, expected)
        code, times = native.inspect(folder, expected_digest=digest)
        with redirect_stdout(None):
            table, costs = trial_costs(folder, code, times)
        tables[case] = table
        print(case, "carry visits/spacing/waits", *(costs[1, k]["C"] for k in ("visits", "spacing", "waits")))
    passed = True
    for case in ("484", "538"):
        for length in (32, 33):
            for mode in ("sum", "peak"):
                before = slice_work(tables[case], length, mode)
                after = slice_work(tables[case+"P"], length, mode)
                print(case, length, mode, before, after, "saving %", percent(before, after))
                passed &= after[0] < before[0] and after[1] <= before[1] and after[2] <= before[2]
    print("Native visit, spacing and wait gate", passed)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable source and device checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("action", choices=("stage", "build", "audit"))
    cli.add_argument("root", type=Path)
    cli.add_argument("--toolkit", type=Path, default=Path("/var/tmp/gfn-cuda"))
    args = cli.parse_args()
    if args.action == "stage":
        stage(args.root, True)
    elif args.action == "build":
        for case in SOURCES:
            print("Building", case)
            native.build(args.root/case, args.toolkit, arms=("parity",))
    else:
        audit(args.root)
