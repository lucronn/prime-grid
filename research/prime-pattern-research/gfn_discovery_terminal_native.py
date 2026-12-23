"""Stage and independently audit local conversion variants against both pinned parity builds."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from pathlib import Path
import re
from tempfile import TemporaryDirectory

import gfn_discovery_parity_native as native


CASES = ("484", "538")
MODES = ("control", "compressed", "exact", "joined", "chained")
INITIAL_BINARIES = {
    ("484", "compressed"): "2db268b09dea8365a3d8c5b1e7f3b71700ba7da083da9bcb5765cd646c18e79b",
    ("484", "exact"): "b8734d30ce0fd8c94e928c2ec4c01d3411de59f798512ca0ed5f5186c6dc42d6",
    ("484", "joined"): "f713d071dc76c76850677f7bd732e7d7ec2e6fac797fc01fd697e60b7d8c344a",
    ("484", "chained"): "46b4dae792bbd4a306bd508b5c79d0fbbaf6c2f455c6de9b0b55e8632bf146f8",
    ("538", "compressed"): "b7d53dca944785fcacddccc2326727ce3fd4678e18d9a0e3630e98b20bee8e4a",
    ("538", "exact"): "3d2883f69654e8a1bc28a0fefc21f1052d24deab4a3fabcd7573c67c34617a45",
    ("538", "joined"): "6c80151aa1b253d682d5bd418a6b39e45d45482de3e45decdeb070922758dc9e",
    ("538", "chained"): "bcd942807a478e6ed473974d77051f4b88dd0fa67a1b61c9b79be6876a143f8f",
}
NARROW_BINARIES = {
    ("484", "compressed"): "75b4c4f029b42dd003bab66e09f0070833623e083e6d1fb5eae9b83d255269ad",
    ("484", "exact"): "edf5da91062f741cd6f75224a595d87cb8141cd4e7041c2f99254d34b635eced",
    ("484", "joined"): "192cf25787be272dcc9646290ce85eec7838288c643c194436e974a4d35db1ee",
    ("484", "chained"): "3757c26051f03e3b97def35ba039dadbf71d5fa06abe9bec52bc15ca628a769b",
    ("538", "compressed"): "d98da502910811d2f652be5a879d87a2b2b1eb9dff5d47276bb99cd468c45b42",
    ("538", "exact"): "bed7b1344d7b1ff63c3f97db531ade78ff74f0d558e4edbba98b2110f70a1bd2",
    ("538", "joined"): "e5e0ddaac1d1069e85e03aabb98b81a9cebf70149f44ddcc316cad58c9a12c3d",
    ("538", "chained"): "7bd5c91ceea0319ace3581abe17f9770fea2954a59adb63771121214b4eeeb7b",
}


def stage(root, write, *, narrow):
    from functools import partial
    from gfn_discovery_terminal_bridge import MODES as variants, variant

    assert MODES[1:] == variants
    stage_cases(root, write, MODES, partial(variant, narrow=narrow))


def stage_cases(root, write, modes, generate):
    from gfn_discovery_match_t4 import manifest
    from gfn_discovery_parity_folds_native import SOURCES, stage as prior

    with TemporaryDirectory() as tmp:
        with redirect_stdout(None):
            prior(Path(tmp), True)
        for case in CASES:
            base = {f.name: f.read_text() for f in (Path(tmp)/case/"parity").iterdir()}
            assert manifest(base) == SOURCES[case]
            for mode in modes:
                folder = root/(case+"_"+mode)/"parity"
                data = base if mode == "control" else generate(base, mode)
                if write:
                    folder.mkdir(parents=True)
                assert data.keys() == base.keys()
                for key, body in data.items():
                    if write:
                        (folder/key).write_text(body)
                    assert (folder/key).read_bytes() == body.encode()
                print(case, mode, manifest(data))


def audit(root, *, narrow):
    from gfn_discovery_parity_folds_native import BINARIES
    from gfn_discovery_parity_work import percent, slice_work, trial_costs
    from gfn_discovery_torus_native import verify_digest
    from gfn_skip_counts import opcode

    stage(root, False, narrow=narrow)
    variants = NARROW_BINARIES if narrow else INITIAL_BINARIES
    for case in CASES:
        tables = {}
        other = None
        for mode in MODES:
            folder = root/(case+"_"+mode)/"parity"
            expected = BINARIES[case] if mode == "control" else variants[case, mode]
            digest = verify_digest(folder, expected)
            with redirect_stdout(None):
                code, times = native.inspect(folder, expected_digest=digest)
                table, _ = trial_costs(folder, code, times)
            tables[mode] = table
            middle, = [s for s in code if "middle" in s]
            # NVCC tags the anonymous compare kernel with a build-specific source ID.
            tag = r"(?<=_ZN62_GLOBAL__N__)[0-9a-f]{8}(?=_29_gfn_discovery_parity_trial_cu_)"
            remainder = {re.sub(tag, "anonymous", s): (body, times[s])
                         for s, body in code.items() if s != middle}
            assert len(remainder) == 7
            if other is None:
                other = remainder
            assert other == remainder
            ops = [opcode(op) for op in code[middle]]
            loads = [op for op in ops if op.startswith("LDG.")]
            sizes = {"LDG.E.SYS": 4, "LDG.E.64.SYS": 8, "LDG.E.128.SYS": 16}
            print(case, mode, table["middle"], "high, signed wide, unsigned wide",
                  ops.count("IMAD.HI"), ops.count("IMAD.WIDE"), ops.count("IMAD.WIDE.U32"),
                  "loads and lane bytes", len(loads), sum(sizes[op] for op in loads),
                  "cubin", digest)

        for mode in MODES:
            for n in (32, 33):
                for metric in ("sum", "peak"):
                    old = slice_work(tables["control"], n, metric)
                    new = slice_work(tables[mode], n, metric)
                    print(case, mode, n, metric, new, percent(old, new))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable source and native checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("action", choices=("stage", "build", "audit"))
    cli.add_argument("root", type=Path)
    cli.add_argument("--initial", action="store_true",
                     help="Generate or audit the original split without the 32-bit move")
    cli.add_argument("--toolkit", type=Path, default=Path("/var/tmp/gfn-cuda"))
    args = cli.parse_args()
    if args.action == "build":
        for point in CASES:
            for arm in MODES:
                print("Building", point, arm)
                native.build(args.root/(point+"_"+arm), args.toolkit, arms=("parity",))
    elif args.action == "stage":
        stage(args.root, True, narrow=not args.initial)
    else:
        audit(args.root, narrow=not args.initial)
