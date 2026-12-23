"""Replay the packed scalar columns against the direct build at fixed placement."""

from argparse import ArgumentParser
from collections import Counter
from dataclasses import replace
from pathlib import Path

from gfn_skip_direct_critical import FOLDED, RETRY, compare, direct, leaders
from gfn_skip_relay_critical import MIDDLE, assigned, fixed_roles
from gfn_skip_weave_critical import aggregate, stress


PACKED_MIDDLE = 62_091_264
PACKED_STEP = 135_885_544
DIRECT_STEP = 143_396_040


def packed():
    """Successful first polls. Only the last tile skips each loop's back edge."""
    carry = [422*16]+[425*16+15]*126+[419*16]
    return replace(
        direct(),
        inverse=[511*16+5*(t >= 3)-16*(t == 126) for t in range(127)],
        forward=[505*16+9-16*(t == 127) for t in range(128)],
        carry=[carry]*32,
        bootstrap=996,
        start=(608, 8768),
        held_tail=(1522-1507-1)*16,
        before_wait=((2315-2070)*16,)*127,
        read=((1813-1522-6)*16-9*15,)*128,
    )


def check_pipeline(code, work, middle, expected):
    """Reconcile every leader and nonleader tile with the two decoded listings."""
    from gfn_skip_signal_counts import ACQUIRE, RELEASE, paths, pcs, retry
    from gfn_skip_slope_counts import target

    def handoffs(body, combined, starts):
        assert not combined
        carry, forward, inverse = starts
        loads = pcs(body, ACQUIRE)
        boot, first, later, ready, reuse = loads
        carried, held, released, written = pcs(body, RELEASE)
        assert boot < first < carry < later < carried < held < forward
        assert forward < ready < released < inverse < reuse < written
        assert body[67].endswith(", 0x2c, PT")
        assert body[target(body[68])].endswith(", 0x16, PT")
        widths = (11, 22, 22, 32, 1)
        penalties = [retry(body, p, w) for p, w in zip(loads, widths, strict=True)]
        assert penalties == [20, 20, 20, 14, 9]
        attempts = (32, 32, 32*126, 22*128, 22*124)
        assert sum(n*k for n, k in zip(attempts, penalties, strict=True)) == RETRY
        assert any(s.endswith(", 0x7b, PT") for s in body[ready:released])
        assert any(s.endswith(", 0x3, PT") for s in body[inverse:reuse])
        assert body[reuse-1].endswith(", -0x1, RZ")
        assert body[released-5].endswith(", 0x2, RZ")
        assert work.held_tail == (forward-held-1)*16
        # Every warp reaches the reuse branch. Only warp zero polls after it.
        assert target(body[reuse-2]) == reuse+10
        assert set(work.before_wait) == {(reuse-1-inverse)*16}
        # The poll leader skips six retry sites. Other warps bypass all 15.
        assert target(body[ready-1]) == target(body[ready+8]) == ready+15
        assert set(work.read) == {(released+1-forward)*16-6-15*15}
        return starts, loads, (carried, held, released, written)

    layout, setup, controls, weighted, total = paths(code, False, ordering_check=handoffs)
    assert setup == (work.bootstrap, work.start[1], work.start[0])
    predicted = Counter()
    for role, tiles in enumerate((work.carry[0], work.forward, work.inverse)):
        for cost in tiles:
            ordinary, leader_extra = divmod(cost, 16)
            predicted[role, False, ordinary+leader_extra] += 1
            predicted[role, True, ordinary] += 1
    assert controls == predicted
    counts = assigned(work, False)
    assert weighted == tuple((counts[r]-work.common)*n for r, n in zip("CFI", (32, 22, 22), strict=True))
    assert total+middle-MIDDLE == expected
    return layout


def native(folder, work, middle, step, boundary):
    """Check the complete internal step and the distinct ordinary interval exit."""
    from gfn_skip_counts import verified
    from gfn_skip_divide8_sass import GROUPS, PER_FIELD, trace
    from gfn_skip_middle_scout_counts import analyze
    from gfn_skip_scale_sass import exits

    kernels = verified(folder)
    _, _, _, middle_ops = analyze(folder, kernels)
    assert middle_ops["visits"] == middle
    columns = {}
    layouts = []
    for name, code in kernels.items():
        if "8pipeline" in name:
            layouts.append(check_pipeline(code, work, middle, step))
        if "7columns" in name:
            role = "inverse" if "ILb1E" in name else "forward"
            columns[role] = PER_FIELD*sum(n*len(trace(code, role, True, group == "S"))
                                          for group, n in GROUPS.items())
    assert len(layouts) == 2 and layouts[0] == layouts[1]
    carry = exits(folder, True)
    assert carry[1] == carry[3] == 33_753_797
    assert carry[1]+sum(columns.values())+middle == boundary
    print(folder.name, "loop starts, acquires, releases", *layouts[0], "exit columns", columns, boundary)
    return layouts[0], columns


def audit():
    base, trial = direct(), packed()
    for work, middle, expected in ((base, FOLDED, DIRECT_STEP), (trial, PACKED_MIDDLE, PACKED_STEP)):
        assert aggregate(work)+middle-MIDDLE == expected
        assert aggregate(stress(work, failures=1)) == aggregate(work)+RETRY
        assert leaders(work) == {"FF": 218, "IF": 94, "II": 40}
        print("Block work, peak pairs, path, step", assigned(work, False), leaders(work),
              fixed_roles(work), expected)
    assert fixed_roles(base) == 1_192_181
    assert fixed_roles(trial) == 1_062_541
    # The inverse path reaches carry 126 and both remaining forward tiles.
    inverse_chain = trial.start[0]+sum(trial.inverse)+trial.carry[0][126]+sum(trial.forward[-2:])
    assert fixed_roles(trial) == inverse_chain
    print("Variant, path, % saved aggregate, path, paired min/max, wins, losses")
    assert compare("both", base, trial, FOLDED, PACKED_MIDDLE) == (352, 0)
    compare("pipeline only", base, trial, FOLDED, FOLDED)
    compare("middle only", base, base, FOLDED, PACKED_MIDDLE)
    for extra in (.05, .25):
        for role in "IFC":
            assert compare(f"both +{extra:.0%} {role}", stress(base, role, extra),
                           stress(trial, role, extra), FOLDED, PACKED_MIDDLE) == (352, 0)
    for roles in ("I", "F", "C", "IF"):
        changed = trial
        for role in roles:
            changed = stress(changed, role, -.05)
        compare("packed -5% "+roles, trial, changed, PACKED_MIDDLE, PACKED_MIDDLE)

    # Only packed column tiles pay the surcharge. Startup and middle stay fixed.
    path_limit = (fixed_roles(base)-inverse_chain)/(sum(trial.inverse)+sum(trial.forward[-2:]))
    total_limit = (DIRECT_STEP-PACKED_STEP)/(22*(sum(trial.inverse)+sum(trial.forward)))
    print("Packed I and F surcharge at path and aggregate equality", path_limit, total_limit)
    for price in (.10, path_limit, .14, .16, total_limit):
        changed = stress(stress(trial, "I", price), "F", price)
        if price == path_limit:
            assert abs(fixed_roles(changed)-fixed_roles(base)) < 1e-6
        if price == total_limit:
            assert abs(aggregate(changed)+PACKED_MIDDLE-MIDDLE-DIRECT_STEP) < 1e-6
        compare(f"packed +{price:.4%} IF", base, changed, FOLDED, PACKED_MIDDLE)
    for n in (1, 10, 25):
        compare(f"both +{n} retries", stress(base, failures=n), stress(trial, failures=n),
                FOLDED, PACKED_MIDDLE)
    print("Extra rounds to aggregate equality", (DIRECT_STEP-PACKED_STEP)/RETRY)
    assert 51*RETRY < DIRECT_STEP-PACKED_STEP < 52*RETRY
    assert fixed_roles(stress(trial, failures=76)) < fixed_roles(base) < fixed_roles(stress(trial, failures=77))
    for n, losses in ((90, 0), (91, 218), (100, 218), (101, 258), (103, 258), (104, 352)):
        assert compare(f"packed +{n} retries", base, stress(trial, failures=n),
                       FOLDED, PACKED_MIDDLE) == (352-losses, losses)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable placement and instruction checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--native", type=Path, nargs=2, metavar=("DIRECT_ROOT", "PACKED_ROOT"))
    args = cli.parse_args()
    if args.native:
        old, new = args.native
        for root, key, schedule, price, total, boundary in (
            (old, "constant", direct(), FOLDED, DIRECT_STEP, 155_040_453),
            (new, "packed", packed(), PACKED_MIDDLE, PACKED_STEP, 150_850_245),
        ):
            one, four = (native(root/f"{key}_{point}", schedule, price, total, boundary)
                         for point in ("one", "four"))
            assert one == four
    audit()
