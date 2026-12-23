"""Compile matched sm_75 builds for the skipped transform with alternate carries."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from pathlib import Path
from struct import pack
from tempfile import TemporaryDirectory

import gfn_discovery_parity_native as native

CASES = ("484", "538")
IMAGES = {
    ("484", "even"): "8354ffe168726697dedf9cd56648745b1719dfa7578267192f8cc15f07f0b1c6",
    ("538", "even"): "a59fd2c54df4773c405757f1fd18089ecd5071aa91059acf47e07bfde8f219aa",
    ("484", "one"): "581b4f0608f2ea873a20a9fce722740c94a56c0d90a66ff0e59929c68928f384",
    ("538", "one"): "2da042adb061495a3e7f691c95e9a1f90773f2486a98237d05d16f0cf321bfaa",
    ("484", "short"): "c436ad02d6ecf4c4d448a7af4c10ec44169bc4df0564b7e24f80f47214694847",
    ("538", "short"): "bd12a589037c076c0702e65b91de871c3c2e0fd7a80a137dd5d6dacfef732d77",
}


def stage(root, arms, write):
    import gfn_discovery_centered_native as centered
    import gfn_discovery_ordinary as ordinary
    import gfn_discovery_parity_kernel as parity
    from gfn_discovery_even_chain import one_payload, payload
    from gfn_discovery_even_pair import even_plan
    from gfn_discovery_match_t4 import manifest
    from gfn_discovery_ordinary_t4 import CONSTANTS
    from gfn_discovery_parity_dense import constants
    from gfn_discovery_parity_schedule import schedule, witness
    from gfn_dither_device import initializer
    from gfn_five_sources import _replace

    with TemporaryDirectory() as tmp:
        centered.stage(Path(tmp), True, ("skipped",))
        for p in (parity.plan(), ordinary.plan()):
            folder = Path(tmp)/f"{p.d}_skipped"/"parity"
            control = {f.name: f.read_text() for f in folder.iterdir()}
            for arm in arms:
                data = control.copy()
                if arm != "K":
                    if arm == "even":
                        trial = even_plan(p)
                        generated = payload(trial)
                    else:
                        trial, generated = one_payload(p, 15 if arm == "short" else 16)
                    for name, text in generated.items():
                        if name in (parity.kernel.PLAN, parity.kernel.CARRY):
                            data[name] = text
                        elif name != "square.cu":
                            assert text == control[name]
                    if p.d == 484:
                        data["parity_constants.hpp"] = constants(trial)
                        data["parity_schedule.h"] = schedule(trial)
                    else:
                        data[CONSTANTS] = ordinary.constants(p=trial)
                        data["parity_schedule.h"] = _replace(
                            ordinary.schedule(), initializer(witness(p)[0]), initializer(witness(trial)[0]))
                    assert sum(data[k] != v for k, v in control.items()) == 4
                target = root/f"{p.d}_{arm}"/"parity"
                if write:
                    target.mkdir(parents=True)
                for name, text in data.items():
                    if write:
                        (target/name).write_text(text)
                    assert (target/name).read_bytes() == text.encode()
                print(p.d, arm, "source", manifest(data))


def inspect(root, case, arm):
    from gfn_discovery_centered_native import BINARIES
    from gfn_discovery_parity_work import trial_costs
    from gfn_discovery_shift_order import schedule, words
    from gfn_discovery_signed_traffic import protocol
    from gfn_discovery_torus_native import verify_digest

    folder = root/f"{case}_{arm}"/"parity"
    pin = BINARIES[case, "skipped"] if arm == "K" else IMAGES[case, arm]
    digest = verify_digest(folder, pin)
    with redirect_stdout(None):
        code, timing = native.inspect(folder, expected_digest=digest)
        epochs = words((folder/"gfn_aligned_octet_dispatch.inc").read_text())
        schedule(epochs)
        table, paths = trial_costs(folder, code, timing)
    expected = b"".join(pack("<152I", *row, *([0]*10)) for row in zip(*epochs, strict=True))
    assert (folder/"square.cubin").read_bytes().count(expected) == 1
    grid = [protocol(body, timing[name]) for name, body in code.items() if "pipeline" in name]
    assert len(grid) == 2 and grid[0] == grid[1]
    assert grid[0][1] == (548, 2211, 71)
    carry = tuple(paths[1, metric]["C"] for metric in ("visits", "spacing", "waits"))
    print(case, arm, "regular carry, epochs excluding polls, exit boundary", carry, table["sum"], table["end"])
    return table, grid[0][1]


def interval(profile, length, mode):
    """Include one successful grid poll per participating block at each barrier."""
    from gfn_discovery_parity_work import slice_work

    table, barrier = profile
    arithmetic = slice_work(table, length, mode)
    return tuple(x+141*40*(length-1)*y for x, y in zip(arithmetic, barrier, strict=True))


def audit(root, arms):
    from gfn_discovery import MIXED, PLAIN
    from gfn_discovery_parity_work import percent

    for case in CASES:
        profiles = {arm: inspect(root, case, arm) for arm in arms}
        reference = profiles["K"]
        for length in (PLAIN, MIXED):
            for mode in ("sum", "peak"):
                base = interval(reference, length, mode)
                for arm, profile in profiles.items():
                    current = interval(profile, length, mode)
                    print(case, arm, length, mode, "visits, spacing, waits, savings %",
                          current, percent(base, current))
                    if current[2] > base[2]:
                        # Sensitivity to a common extra delay per reached nonempty mask.
                        threshold = (base[1]-current[1])/(current[2]-base[2])
                        print("Spacing break-even per wait", round(threshold, 6))


def main():
    if not __debug__:
        raise RuntimeError("Enable build and control checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("action", choices=("stage", "build", "audit"))
    cli.add_argument("root", type=Path)
    cli.add_argument("--arms", choices=("K", "even", "one", "short"), nargs="+",
                     default=("K", "even", "one", "short"))
    cli.add_argument("--toolkit", type=Path, default=Path("/var/tmp/gfn-cuda"))
    args = cli.parse_args()
    if args.action == "audit" and "K" not in args.arms:
        cli.error("The native audit requires the K control")
    if args.action == "build":
        for case in CASES:
            for arm in args.arms:
                print("Building", case, arm)
                native.build(args.root/f"{case}_{arm}", args.toolkit, arms=("parity",))
    else:
        stage(args.root, args.arms, args.action == "stage")
        if args.action == "audit":
            audit(args.root, args.arms)


if __name__ == "__main__":
    main()
