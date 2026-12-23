"""Offline matched T4 arithmetic comparisons and time limits for the next interval."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from decimal import Decimal as D
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

import gfn_direct_sass as native
import gfn_ring_campaign_replay as split
import gfn_ring_interval_replay as interval
import gfn_ring_sustained_replay as ring
from gfn_ring_t4 import carry
import gfn_skip_slope_price as price
import gfn_skip_wings_interval as wings
from gfn_skip_wings_t4 import configuration
import gfn_warp_floor_replay as floor
import gfn_warp_vector_replay as vector
from gfn_warp_vector_t4 import vector_middle


# Keep measured order, even for runs failing a timing or resource gate.
RUNS = (
    (vector, "four", "93d27d24615445acac430a87c07712ba"),
    (vector, "one", "b8efff39ce9f482da4d28155730172a6"),
    (floor, "four", "2a103da93d84405197d7e203795b8461"),
    (ring, "four", "cfb64521e0dc4b78b0b6d2611cf66051"),
    (ring, "one", "0c386b95c9004fcab689690c705d7445"),
    (split, "four", "e8313ca449ed4be991733d2b57fdeb79"),
    (split, "one", "d4cc843469b14b8b9218dce26e9bc360"),
    (interval, "one", "72c9648fce724d76b2dc8927c99dda8e"),
)


def archive(module, point, identifier):
    reader = module.parser
    with redirect_stdout(None):
        run = reader.replay(point, identifier)
    folder = reader.RACE/("cuda-"+reader.configuration(point).name)/identifier
    receipt, = json.loads((folder/"budget.json").read_bytes())["history"]
    raw = (folder/"report.json").read_bytes()
    assert sha256(raw).hexdigest() == receipt["report_sha256"]
    report = json.loads(raw)
    assert "V13.0.88" in report["version"]
    assert [k for k, clean in enumerate(run.result.kernels) if not clean] == ([7] if module is vector else [])
    duration = D(str(receipt["received"]))-D(str(receipt["started"]))
    return run, folder/"source", duration


def series(module, run):
    """Return the two measured arms in source order and the original ring's row rates."""
    rows = run.result.slices
    if module is interval:
        scored = interval.scored(run, 0)+interval.scored(run, 1)
        total = interval.totals(scored)
        spent = sum(interval.totals(rows))
        original = [(r.index, r.phase, r.count, r.original) for r in rows]
    else:
        scored = run.scored(0)+run.scored(1)
        total = [vector.total(scored, arm) for arm in (vector.O, vector.V)]
        spent = sum(vector.total(rows, arm) for arm in range(4))
        original = []
        if module in (ring, split):
            arm = vector.V if module is ring else vector.O
            # The short four-way parser maps physical round 14 to cycle 4.
            original = [(r.cycle+10, r.phase, r.count, r.rate(arm)) for r in rows]
    steps = sum(row.count for row in scored)
    assert steps == (24968 if module is interval else 4680)
    print("Scored", steps, *(round(ms/steps, 7) for ms in total), "saved %", round(100*(1-total[1]/total[0]), 6))
    return original, spent/1000


def ring_rates(module, run, original):
    warmup = 4 if module is interval else 14
    scored = [(i, p, n, t) for i, p, n, t in original if i >= warmup]
    clocks = [run.readings[i, p][0] for i, p, n, t in scored]
    temperatures = [run.readings[i, p][1] for i, p, n, t in scored]
    print("MHz and C", min(clocks), max(clocks), min(temperatures), max(temperatures))
    for low in (True, False):
        group = [(n, t) for (_, _, n, t), clock in zip(scored, clocks, strict=True) if (clock < 500) == low]
        if group:
            print("Below 500 MHz" if low else "At least 500 MHz", len(group),
                  round(sum(n*t for n, t in group)/sum(n for n, t in group), 7))
    slowest = max(t for i, p, n, t in original)
    print("Peak ms and matching start clocks", slowest,
          [run.readings[i, p][0] for i, p, _, t in original if t == slowest])
    return slowest


def standalone(root, archived):
    """Bind the three separately compiled transform schedules to their original source."""
    layouts = native.generate()
    counts = []
    for arm, module, namespace in (("scalar8", vector, "oct_detail"),
                                   ("vector8", floor, "oct_detail"),
                                   ("original8", floor, "floor_detail")):
        folder = root/arm
        control = archived[module, "four"]
        source = layouts[arm]
        assert (folder/"gfn_pair_transform.cuh").read_text() == source
        body = source[source.index("namespace detail {"):source.index("} // namespace detail")]
        actual = (control/"gfn_pair_transform.cuh").read_text()
        assert body.replace("namespace detail", "namespace "+namespace) in actual
        for name in ("gfn_oriented.cuh", "gfn_dither_ntt.h"):
            assert (folder/name).read_bytes() == (control/name).read_bytes()
        kernels = native.assembly((folder/"assembly.txt").read_text(), False)
        assert kernels == native.assembly((folder/"second.txt").read_text(), True)
        groups = [native.path(code)[0] for code in kernels.values()]
        visits = sum(group.total() for group in groups)
        products = sum(group[k]+group[k+".U32"] for k in ("IMAD", "IMAD.HI", "IMAD.WIDE") for group in groups)
        print(arm, "warp visits, products", visits, products)
        counts.append(visits)
    vec = vector_middle()
    for point in ("one", "four"):
        assert vec in (archived[vector, point]/"gfn_pair_transform.cuh").read_text()
        assert (archived[vector, point]/"gfn_oct_plan.h").read_bytes() == (
            archived[ring, point]/"gfn_oct_plan.h").read_bytes()
    assert counts == [4293, 4345, 4185]
    assert carry((archived[floor, "four"]/"gfn_oct_carry.cuh").read_text()) == (
        archived[ring, "four"]/"gfn_oct_carry.cuh").read_text()
    return counts


def matched(root, archived, counts):
    for point in ("one", "four"):
        folder = root/point
        for name in ("gfn_pair_transform.cuh", "gfn_ring_kernel.cuh", "gfn_oct_carry.cuh", "gfn_oct_plan.h"):
            assert (folder/name).read_bytes() == (archived[ring, point]/name).read_bytes()
        text = (folder/"assembly.txt").read_text()
        assert wings.compiled_groups(text, wings.ORIGINAL[:2]) == (wings.BODY_DIGESTS[point][0], 11568)
        assert wings.compiled_groups(text, wings.ORIGINAL[1:]) == (wings.BOUNDARIES[point][0], 5136)
        profile = wings.arithmetic(text, wings.ORIGINAL)
        internal, edges = profile
        print(point, "whole-step static % saved, vector, floor, ring")
        for mult in (1, 3):
            ordinary = edges[mult]
            scalar, packed, alternate = [ordinary+wings.MIDDLE*(n-counts[-1]) for n in counts]
            print(mult, *(round(100*(1-b/a), 6) for a, b in
                          ((scalar, packed), (packed, alternate), (alternate, internal[mult].total()))))


def stress(peak, residual):
    """Extend the single slowest ring observation over both arms, including warmup."""
    window = configuration("one").window
    assert window == configuration("four").window == 780
    steps = 2*12*(1584+1537)
    allowance = 1000*(window-12-residual)
    print("Worst observation ms and residual s", peak, residual)
    print("Stress receipt s, spare s", residual+steps*peak/1000, (allowance-steps*peak)/1000)
    print("Possible revised slowdown % at fixed control", round(200*(allowance/(steps*peak)-1), 6))

    # Price a uniform slowdown on both original phases using the actual
    # frozen envelope. Hold common preparation and export at their floors.
    mixed, plain, draw, export = price.REFERENCE
    assert F(peak) >= max(mixed, plain)
    old_reference = price.timing.prices(*price.REFERENCE)
    for bridge in (0, 30):
        def old(rate):
            return price.timing.prices(rate, rate, draw+bridge, export)

        for index, bills in enumerate(price.campaigns()):
            target = price.years(bills, price.REFERENCE)
            threshold = min((target*F(price.YEAR)-b.seconds(0, 0, draw+bridge, export))*1000/(b.mixed+b.plain)
                            for b in bills)
            assert price.years(bills, (threshold, threshold, draw+bridge, export)) == target
            # The older price is affine when the two phase rates stay equal.
            legacy = 6+(old_reference[index]-old(F(6))[index])/(old(F(7))[index]-old(F(6))[index])
            assert old(legacy)[index] == old_reference[index]
            limit = min(threshold, legacy)
            print("Bridge ms, current and previous break-even ms, required reduction %", bridge,
                  round(float(threshold), 8), round(float(legacy), 8), round(100*float(1-limit/F(peak)), 8))


def main(native_root, workers):
    sources = {}
    residuals, rates = [], []
    for module, point, archive_id in RUNS:
        print(module.__name__, point)
        run, folder, duration = archive(module, point, archive_id)
        sources[module, point] = folder
        original, timed = series(module, run)
        if original:
            assert duration > timed
            residuals.append(duration-timed)
            rates.append(ring_rates(module, run, original))
            print("Residual seconds", round(duration-timed, 6))
    matched(workers, sources, standalone(native_root, sources))
    stress(max(rates), max(residuals))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable offline audit assertions")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("native_root", type=Path)
    cli.add_argument("workers", type=Path)
    args = cli.parse_args()
    main(args.native_root, args.workers)
