"""Build and audit complete parity trials with seventeen centered layers."""

from argparse import ArgumentParser
from collections import Counter
from contextlib import redirect_stdout
from pathlib import Path

import gfn_discovery_parity_native as native
from gfn_discovery_terminal_native import CASES, NARROW_BINARIES, stage_cases


MODES = ("control", "chained", "cached", "folded", "parallel")
FOLLOWUP = ("wide", "skipped", "mixed")
BINARIES = {
    ("484", "cached"): "9370523d8fecc41e1cb3e4d1c05e99e3d1e9e1b85e59644bd96582509a93c473",
    ("484", "folded"): "cbf09f7aaf09dfbeeb9e717f577f6b5f3c9c7b66398ea4017ac79cdacaf7f98f",
    ("484", "parallel"): "589efa1d85cbbe4652549e6e8ec7e0b156ae67c3565fafb2f0393590f3466f63",
    ("538", "cached"): "a17fc7fcef798df342d3e1efe7b39d5917522a13a1051ae8545e40ef3c06be5c",
    ("538", "folded"): "855d9c280523d2cb379a67d36ba08829f4295da0ad4bd7307488098023011316",
    ("538", "parallel"): "432af6d56f27afc2da1df65be958bc8d17ae65a0ba405d0d170870cfc79792a1",
    ("484", "wide"): "800db4fe8d5d8ff5a5a2e82f0215fb0dc14c8ef3c09d900f81c15b5d5f4f84e7",
    ("484", "skipped"): "e8e70e90edf192b92712726cedc046dfdc83e742acc47e5afa965f4ed21d16ab",
    ("484", "mixed"): "628656a0f9161fb15015b555e698c423645b556e3e3c2c2b98c0cb9fcc4763de",
    ("538", "wide"): "db7fce39a3595294569a47720160ab4fa1baedef9ca4a9b077a065186626395f",
    ("538", "skipped"): "57a4a54ce5992953011c753e8f7b87bc3384c987d692777df37544fdcdb662d8",
    ("538", "mixed"): "6c011cc549069505eb0cd637feea88ae072e700dc3191297d1c8196efe90d961",
}


def stage(root, write, modes):
    from gfn_discovery_centered_pair import MODES as variants, FOLLOWUP as extra, variant
    from gfn_discovery_terminal_bridge import variant as bridge

    def generate(base, mode):
        return bridge(base, mode) if mode == "chained" else variant(base, mode)

    assert MODES[2:] == variants and extra == FOLLOWUP
    stage_cases(root, write, modes, generate)


def mix(code):
    from gfn_skip_counts import opcode

    ops = Counter(opcode(line) for line in code)
    loads = {op: count for op, count in ops.items() if op.startswith("LDG.")}
    sizes = {"LDG.E.SYS": 4, "LDG.E.64.SYS": 8, "LDG.E.128.SYS": 16}
    reads = sum(n*sizes[op] for op, n in loads.items())
    return (ops["IMAD"], ops["IMAD.HI"], ops["IMAD.WIDE"], ops["IMAD.HI.U32"],
            ops["IMAD.WIDE.U32"], sum(loads.values()), reads)


def inspect(folder, case, mode):
    from gfn_discovery_direct_paths import roles
    from gfn_discovery_parity_folds_native import BINARIES as controls
    from gfn_discovery_parity_work import trial_costs
    from gfn_discovery_torus_native import verify_digest

    if mode == "control":
        digest = verify_digest(folder, controls[case])
    elif mode == "chained":
        digest = verify_digest(folder, NARROW_BINARIES[case, mode])
    else:
        digest = verify_digest(folder, BINARIES[case, mode])
    with redirect_stdout(None):
        code, timing = native.inspect(folder, expected_digest=digest)
        table, costs = trial_costs(folder, code, timing)
    counts = {}
    for symbol, body in code.items():
        if "pipeline" in symbol:
            for label, path in roles(body, False).items():
                if label in ("F", "I"):
                    count = mix([body[i] for i in path])
                    assert counts.setdefault(label, count) == count
        if "middle" in symbol:
            counts["middle"] = mix(body[:body.index("EXIT")+1])
    for label in ("F", "I", "middle"):
        triple = table[label] if label == "middle" else tuple(
            costs[1, axis][label] for axis in ("visits", "spacing", "waits"))
        print(case, mode, label, triple, counts[label])
    return table


def audit(root, followup):
    from gfn_discovery_parity_work import percent, slice_work

    stage(root, False, MODES)
    if followup:
        stage(followup, False, FOLLOWUP)
    for case in CASES:
        tables = {m: inspect(root/(case+"_"+m)/"parity", case, m) for m in MODES}
        if followup:
            for mode in FOLLOWUP:
                tables[mode] = inspect(followup/(case+"_"+mode)/"parity", case, mode)
        for n in (32, 33):
            for metric in ("sum", "peak"):
                base = slice_work(tables["control"], n, metric)
                chained = slice_work(tables["chained"], n, metric)
                for mode in tuple(tables)[2:]:
                    after = slice_work(tables[mode], n, metric)
                    print(case, n, metric, mode, after, percent(base, after), percent(chained, after))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable source and native checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("action", choices=("stage", "build", "audit"))
    cli.add_argument("root", type=Path)
    cli.add_argument("--followup", type=Path, help="Stage or build only extra modes, audit both sets")
    cli.add_argument("--toolkit", type=Path, default=Path("/var/tmp/gfn-cuda"))
    args = cli.parse_args()
    directory = args.followup or args.root
    modes = FOLLOWUP if args.followup else MODES
    if args.action == "stage":
        stage(directory, True, modes)
    elif args.action == "build":
        for point in CASES:
            for arm in modes:
                print("Building", point, arm)
                native.build(directory/(point+"_"+arm), args.toolkit, arms=("parity",))
    else:
        audit(args.root, args.followup)
