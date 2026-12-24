"""Check both reduced instruction schedules on the linked physical parity harness."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from pathlib import Path
from tempfile import TemporaryDirectory

import gfn_discovery_parity_native as native


CONTROLS = ("484", "538")
CASES = tuple(name+suffix for name in CONTROLS for suffix in ("", "N", "R"))
SOURCES_NEW = {
    "484N": "b5690663b1c2f6e6374b4a30e3ff6679155086b754a9368c6fc1fbc1a8e411b6",
    "484R": "cd0359d5a056788338645802a7376065c3db1210b1720a6bd14a9155c99fded7",
    "538N": "be177073f79dd773b52a5ca6af3378ab116673912fdff520a622810901ec74ad",
    "538R": "96aada9009279233ae2ade2d9b4c37f021a695e3055efe636348afcb5d3d5e6d",
}
BINARIES_NEW = {
    "484N": "ad456cfd88595b81c8910ce4c879cc3f5ff3e2bd30ed361bef3062376b9f7c38",
    "484R": "e28daae49b9e570d238346698bc4d3671c03c61a23cea8c8e1b8948238f041c9",
    "538N": "8bed849c52a230d8eb7e5a0fea2e1e7002c90ee2b314fe4260b31991833eb521",
    "538R": "17c3830f2935e6c16e2f0a28a4074e337af55a7d6a6f7a598578abdc866ade7e",
}


def stage(root, save):
    from gfn_discovery_parity_folds_native import SOURCES, stage as baseline
    from gfn_discovery_match_t4 import manifest
    from gfn_family_reverse_compile import ordinary, parity, split

    # Reuse the signed-off input sets, excluding the earlier 24-bit experiment.
    with TemporaryDirectory() as directory:
        original = Path(directory)
        with redirect_stdout(None):
            baseline(original, True)
        for p in (parity.plan(), ordinary.plan()):
            name = str(p.d)
            control = {f.name: f.read_text() for f in (original/name/"parity").iterdir()}
            assert manifest(control) == SOURCES[name]
            for suffix in ("", "N", "R"):
                source = split(control, p, suffix == "R") if suffix else control
                case = name+suffix
                folder = root/case/"parity"
                if save:
                    folder.mkdir(parents=True)
                for key, body in source.items():
                    if save:
                        (folder/key).write_text(body)
                    assert (folder/key).read_bytes() == body.encode()
                expected = SOURCES_NEW[case] if suffix else SOURCES[case]
                assert manifest(source) == expected
                print(case, "source digest", expected)


def audit(root):
    from gfn_discovery_parity_folds_native import BINARIES
    from gfn_discovery_torus_native import verify_digest
    from gfn_discovery_parity_work import percent, slice_work, trial_costs

    stage(root, False)
    tables = {}
    for case in CASES:
        folder = root/case/"parity"
        expected = BINARIES[case] if case in CONTROLS else BINARIES_NEW[case]
        digest = verify_digest(folder, expected)
        print(case, "raw cubin", digest)
        with redirect_stdout(None):
            code, times = native.inspect(folder, expected_digest=digest)
            for factor in (1, 3):
                tables[case, factor], costs = trial_costs(folder, code, times, factor=factor)
            if case in CONTROLS:
                common, _ = trial_costs(folder, code, times)
                assert tables[case, 1] == tables[case, 3] == common
        for factor in (1, 3):
            metrics = [costs[factor, k]["C"] for k in ("visits", "spacing", "waits")]
            print(case, factor, "carry visits, spacing, waits", *metrics)
    for case in CASES:
        if case in CONTROLS:
            continue
        control = case[:-1]
        passed = True
        # Each internal boundary and the last exit can have different bits.
        # At a fixed exit, every mixed cost lies between the two pure cases.
        one, three = tables[case, 1], tables[case, 3]
        assert one["middle"] == three["middle"]
        for last in (1, 3):
            exit_cost = tables[case, last]["end"]
            for length in (32, 33):
                good = set(range(length))
                for mode in ("sum", "peak"):
                    before = slice_work(tables[control, 1], length, mode)
                    start = slice_work(dict(one, end=exit_cost), length, mode)
                    finish = slice_work(dict(three, end=exit_cost), length, mode)
                    delta = [b-a for a, b in zip(one[mode], three[mode], strict=True)]
                    for count in range(length):
                        after = tuple(a+count*d for a, d in zip(start, delta, strict=True))
                        if count == length-1:
                            assert after == finish
                        if after[0] >= before[0] or after[1] > before[1] or after[2] > before[2]:
                            good.discard(count)
                    print(case, last, length, mode, "saving % at 0 and all internal triples",
                          percent(before, start), percent(before, finish))
                print(case, last, length, "passing counts of internal triples", sorted(good))
                passed &= len(good) == length
        print(case, "pass", passed)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic and schedule checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("action", choices=("stage", "build", "audit"))
    cli.add_argument("root", type=Path)
    cli.add_argument("--toolkit", type=Path, default=Path("/var/tmp/gfn-cuda"))
    args = cli.parse_args()
    if args.action == "stage":
        stage(args.root, True)
    elif args.action == "build":
        for case in CASES:
            native.build(args.root/case, args.toolkit, arms=("parity",))
    else:
        audit(args.root)
