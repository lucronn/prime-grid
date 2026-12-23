"""Verify the scaled-root workers, their signed exits and paired T4 receipts."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from decimal import Decimal, localcontext
from functools import partial
from pathlib import Path

import gfn_skip_interval_check as checks
import gfn_skip_interval_fixtures as fixtures
import gfn_skip_launch_check as launches
import gfn_skip_slope_price as price
import gfn_skip_slope_replay as slope
from gfn_skip_root_t4 import configuration
from gfn_skip_counts import opcode
from gfn_warp_replay import receipt_parser


MANIFESTS = {
    "one": {"e6946e769e699ff6511de574d2841990ecca1c9c349deee301162d2833d82fce"},
    "four": {"68775c97b16557267f466e5f3ec717e4e8ec82602dffe506b31f4398378bbeac"},
}
KERNELS = {
    "one": ("2425eb1f7a7f610563958d5619469bbcc4eb0a967509ed45f3dd22ac9164e664", 9512),
    "four": ("bfdbf3f97d6c4a146870d39c6b35c3353a7d58cf9ae937caa7f4033dd1f3af75", 9512),
}
parser = receipt_parser(configuration, MANIFESTS)
parser.KERNELS = slope.parser.KERNELS
parser.measurements = partial(slope.baseline.read_run, reader=parser)


def boundary_work(folder, columns=(633, 654)):
    """Standalone forward, middle, inverse and final carry for one timed interval."""
    header, *blocks = (folder/"assembly.txt").read_text().split("Function : ")
    selected = [s for s in blocks if s.startswith(("_ZN10skip_carry5carry", "_ZN14skip_transform6detail"))]
    code = checks.instructions("Function : ".join([header, *selected]), False)
    spans = {}
    carries = {}
    # One warp visits the suffix if any of its 32 lanes has a valid digit.
    full_blocks, tail = divmod(1 << 21, 254)
    launched = (full_blocks + bool(tail))*8
    emitting = full_blocks*8 + ((tail+2+31)//32 if tail else 0)
    assert (launched, emitting) == (66056, 66053)
    for name, body in code.items():
        path = body[:body.index("EXIT")+1]
        ops = [opcode(line) for line in path]
        assert not any(op.startswith(("BRA", "JMP", "CALL", "RET")) for op in ops)
        if "skip_carry" in name:
            assert ops.count("EXIT") == ops.count("BAR.SYNC") == 2
            prefix = path.index("@P0 EXIT")+1
            multiplier = int(name.split("ILb1ELi")[1][0])
            carries[multiplier] = launched*prefix+emitting*(len(path)-prefix)
        else:
            assert ops.count("EXIT") == 1
            role = "middle" if "6middle" in name else "inverse" if "ILb1E" in name else "forward"
            assert ops.count("BAR.SYNC") == (2 if role == "middle" else 1)
            spans[role] = len(path)
    assert spans == {"forward": columns[0], "middle": 1452, "inverse": columns[1]}
    # All three geometries have 11 * 4096 warps, with one middle per step.
    edges = 11*4096*sum(spans.values())
    return tuple(edges+carries[multiplier] for multiplier in (1, 3))


def raw_controls(point, data, *, wings=False):
    """Reject changes to a whole row, another worker's marker, or the wall budget."""
    rows = data["trial"].splitlines()

    def reject(lines, **options):
        try:
            price.timing.audit(lines, **options)
        except ValueError:
            return
        raise AssertionError("accepted a damaged or mislabeled transcript")

    variant = dict(wings=wings, root=not wings)
    assert len(rows) == 194
    for i in range(len(rows)):
        reject(rows[:i]+["MALFORMED"]+rows[i+1:], **variant)
    reject(rows)
    reject(rows[:-1]+[slope.configuration(point).success], **variant)
    reject(rows, legacy=True, **variant)
    reject(rows, trial_seconds=data["trial_seconds"]-Decimal(".0001"), **variant)
    if wings:
        reject(rows, root=True)
        reject(rows[:-1]+[configuration(point).success], **variant)
        reject(rows, root=True, wings=True)
    return len(rows)+4+3*int(wings)


def controls(root, reader=parser, *, wings=False):
    """Run both readers on individual and pooled fixtures with the native resource log."""
    audited, verified = [], []
    for point in ("one", "four"):
        with redirect_stdout(None):
            run, rejected = fixtures.controls(point, root, reader)
            entries, _ = fixtures.kernels((root/point/"full_compiler.txt").read_text(), reader)
            data = fixtures.fixture(point, f"{fixtures.exponent_head(point):b}", entries, "", reader)
            reading = price.timing.audit(data["trial"], root=not wings, wings=wings,
                                         trial_seconds=data["trial_seconds"])
            assert reading.point == point and reading.passed and rejected == 353
            raw_rejected = raw_controls(point, data, wings=wings)
            fixtures.price_checks([run])
            price.paired_gate([reading], [run])
        verified.append(run)
        audited.append(reading)
        print(point, "malformed controls rejected", rejected, "independent raw controls", raw_rejected)
    with redirect_stdout(None):
        fixtures.price_checks(verified)
        price.paired_gate(audited, verified)
    print("Pooled prices passed")
    launches.main(reader.configuration)


def main(reader=parser, kernels=KERNELS, *, wings=False, description=__doc__):
    if not __debug__:
        raise RuntimeError("enable receipt assertions")
    cli = ArgumentParser(description=description, allow_abbrev=False)
    actions = cli.add_mutually_exclusive_group(required=True)
    for action in ("stage", "replay", "audit", "controls"):
        actions.add_argument("--"+action, type=Path, metavar="DIR")
    actions.add_argument("--one", metavar="ATTEMPT")
    cli.add_argument("--replication", metavar="ATTEMPT")
    args = cli.parse_args()
    if args.replication and (not args.one or args.one == args.replication):
        cli.error("replication requires two distinct attempt IDs")
    with localcontext() as context:
        context.prec = 60
        if args.stage:
            checks.stage(args.stage, reader, 70 if wings else 69)
        elif args.replay:
            checks.replay(args.replay, reader, True)
        elif args.audit:
            checks.audit(args.audit, reader, kernels)
            columns = (614, 635) if wings else (633, 654)
            for point in reader.MANIFESTS:
                print(point, "boundary warp visits at x1 and x3", *boundary_work(args.audit/point, columns))
        elif args.controls:
            controls(args.controls, reader, wings=wings)
        else:
            price.check_receipts(args.one, args.replication, reader=reader, root=not wings, wings=wings)


if __name__ == "__main__":
    main()
