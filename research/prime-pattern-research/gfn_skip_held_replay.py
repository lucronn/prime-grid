"""Reproduce, audit and price the scaled raw held-tile T4 comparison."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from decimal import localcontext
from fractions import Fraction
from pathlib import Path

import gfn_skip_held_timing as timing
import gfn_skip_held_sass as standalone
import gfn_skip_interval_check as checks
import gfn_skip_launch_check as launches
import gfn_skip_scale_checkpoint as checkpoint
import gfn_skip_slope_price as price
import gfn_skip_wings_interval as wings
from gfn_skip_held_t4 import configuration
from gfn_skip_interval_replay import replay, require_independent


MANIFESTS = {
    "one": {"08692b1531952cb3ed1a60d3d77270ae632aa8aadf519bbffce8f7119b821ff6"},
    "four": {"441e48686c2dd734cbcf9670174cd264535e463f3675e3fc33236185cae8cd9a"},
}
KERNELS = {
    "one": ("81bdc42e1d3e392b54aad48adce329d232542ff4333ae878a99d0cb69b4c20d3", 9024),
    "four": ("5a06e9db5317b1149c9847b76f6e68e0e7aaaf51576e81841d4f5aee6c879f58", 9024),
}
EDGES = {
    "one": "5bd2de806119875c04f9cb4746ebd38063dc0e5f67de8de7973862f135d745bc",
    "four": "f352380f94ea3b41d1d58b123963537181d46323cc1d45676f5144f6f74501ae",
}
reader = timing.build_parser(configuration, MANIFESTS)


def audit(root, native, *, reader=reader, kernels=KERNELS, arm="raw", verifier=standalone,
          edges=EDGES, edge_sites=3856):
    """Check the measured control and compare all seven new kernels with standalone code."""
    verifier.check_files(native)
    checks.audit(root, reader, kernels)
    for point in reader.MANIFESTS:
        folder = root/point
        old = wings.sustained.configuration(point)
        hashes, digest = wings.source_manifest(old)
        assert digest in wings.sustained.MANIFESTS[point]
        current = wings.sources(folder, reader.configuration(point).files)
        for file in ("gfn_pair_transform.cuh", "gfn_oct_carry.cuh", "gfn_oct_plan.h", "gfn_ring_kernel.cuh"):
            assert hashes[file] == current[file]
        assert old.payload()["gfn_ring_segment.cuh"].strip() in (folder/"gfn_ring_segment.cuh").read_text()
        text = (folder/"assembly.txt").read_text()
        assert checks.compiled_groups(text, wings.ORIGINAL[1:]) == (wings.BOUNDARIES[point][0], 5136)
        assert checks.compiled_groups(text, wings.WINGS[1:]) == (edges[point], edge_sites)
        header, *sections = text.split("Function : ")
        for prefix, listing, count in ((wings.WINGS[:2], "assembly", 5), (wings.WINGS[2:], "exit_assembly", 2)):
            selected = [s for s in sections if s.startswith(prefix)]
            actual = checks.instructions("Function : ".join([header, *selected]), False, kernel_count=count)
            expected = checks.instructions((native/(arm+"_"+point)/(listing+".txt")).read_text(),
                                           False, kernel_count=count)
            assert [actual[k] for k in sorted(actual)] == [expected[k] for k in sorted(expected)]
        print(point, "control and seven integrated", arm, "bodies verified")


def campaign(runs):
    """Require timing, then strict savings on both tariffs with all scale arithmetic."""
    transfer = timing.rates(*runs)
    fees = tuple(map(Fraction, checkpoint.prices()))
    assert tuple(round(float(f), 6) for f in fees) == (1.321745, 1.335101)
    frozen = price.prices(*price.REFERENCE)
    matched = price.prices(*transfer.original, transfer.draw, transfer.export)
    revised = price.prices(*transfer.revised, transfer.draw, transfer.export)
    stress = price.prices(*transfer.adverse, transfer.draw, transfer.export)
    assert transfer.bridge == 0
    for label, original, control, candidate, adverse in (
            ("Previous widths", transfer.frozen_years, transfer.original_years,
             transfer.revised_years, transfer.adverse_years),
            ("Inherited widths", frozen, matched, revised, stress)):
        charged = tuple(a+b for a, b in zip(candidate, fees, strict=True))
        stressed = tuple(a+b for a, b in zip(adverse, fees, strict=True))
        price.show(label+" frozen", original)
        price.show(label+" matched", control)
        price.show(label+" scaled", charged)
        price.show(label+" adjacent-pair stress", stressed)
        for old, same, new in zip(original, control, charged, strict=True):
            if new >= min(old, same):
                raise ValueError(label+" failed to beat both comparison budgets")
            price.show("Savings vs matched T4-years, %, speedup", (same-new, 100*(same-new)/same, same/new))
    return transfer


def controls(root, reader=reader):
    runs = timing.controls(reader, root)
    with redirect_stdout(None):
        for sample in ([runs[0]], [runs[1]], runs):
            campaign(sample)
    print("Synthetic single and pooled comparisons passed with scaled checkpoint charges")
    launches.main(reader.configuration)


def main(reader=reader, *, description=__doc__, kernels=KERNELS, arm="raw", verifier=standalone,
         file_count=71, edges=EDGES, edge_sites=3856):
    if not __debug__:
        raise RuntimeError("enable source and arithmetic checks")
    cli = ArgumentParser(description=description, allow_abbrev=False)
    action = cli.add_mutually_exclusive_group(required=True)
    for option in ("stage", "replay", "controls"):
        action.add_argument("--"+option, type=Path, metavar="DIR")
    action.add_argument("--audit", type=Path, nargs=2, metavar=("WORKERS", "NATIVE"))
    action.add_argument("--one", metavar="ATTEMPT")
    cli.add_argument("--replication", metavar="ATTEMPT")
    args = cli.parse_args()
    if args.replication and (not args.one or args.replication == args.one):
        cli.error("replication requires two independent receipts")
    with localcontext() as context:
        context.prec = 60
        if args.stage:
            checks.stage(args.stage, reader, file_count)
        elif args.replay:
            checks.replay(args.replay, reader, True)
        elif args.controls:
            controls(args.controls, reader)
        elif args.audit:
            audit(*args.audit, reader=reader, kernels=kernels, arm=arm, verifier=verifier,
                  edges=edges, edge_sites=edge_sites)
        else:
            first, receipt = replay("one", args.one, reader)
            campaign([first])
            if args.replication:
                second, replica = replay("four", args.replication, reader)
                require_independent(receipt, replica)
                campaign([second])
                campaign([first, second])
                print("Independent timing and scaled arithmetic price checks passed")


if __name__ == "__main__":
    main()
