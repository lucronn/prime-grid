"""Replay the four compact-row arithmetic variants on both native sm_75 builds.

Run on the compiled directory containing row_one through combined_four.
Issue counts and encoded stall sums include the middle, regular carry, active
columns and idle column dispatch. The common grid controls, polling, entry,
bootstrap and strict exits are excluded. Fixed peaks use the same placement
and helper choices on each side. These are static sensitivities to scheduling.
"""

from argparse import ArgumentParser
from functools import cache
from hashlib import sha256
from pathlib import Path

from gfn_skip_counts import instructions, opcode
from gfn_skip_placement import savings
from gfn_skip_root_lift import ARMS, sources
from gfn_skip_root_stalls import analyze, role_paths, supports
from gfn_skip_slope_counts import compare, exposure, peak
from gfn_skip_slope_native import fingerprint


SOURCE_PIN = "3e0f0b13aed4c164592e582a34eb6b4a7c23a313d415c2d246a72e6315d354cc"
CUBIN_PIN = "6a3a54fff8df8f960104fea4bf1aa8ab6fada93ecd0379f537b6dd1022d2aecd"
POINTS = ("one", "four")
ROUTES = ("direct", "carry_fallback", "column_fallback", "both_fallback")


def check_inputs(root):
    """Pin the sorted mapping from build name to source manifest and cubin hash."""
    generated = sha256()
    binaries = sha256()
    names = sorted(f"{arm}_{point}" for arm in ARMS for point in POINTS)
    assert len(names) == 8
    for name in names:
        folder = root/name
        expected = sources(*name.split("_"))
        assert len(expected) == 7
        for leaf, content in expected.items():
            if (folder/leaf).read_bytes() != content.encode():
                raise ValueError(f"changed source {name}/{leaf}")
        kernel = expected["gfn_ring_kernel.cuh"]
        assert "tiles == 128" in kernel and "epoch<tiles+2" in kernel
        assert kernel.count("grid.sync()") == kernel.count("if (epoch) grid.sync();") == 1
        generated.update(f"{name} {fingerprint(expected)}\n".encode())
        digest = sha256((folder/"square.cubin").read_bytes()).hexdigest()
        binaries.update(f"{name} {digest}\n".encode())
    if generated.hexdigest() != SOURCE_PIN or binaries.hexdigest() != CUBIN_PIN:
        raise ValueError("unexpected eight-build source or cubin manifest")
    print("56 regenerated sources", SOURCE_PIN)
    print("8 cubins", CUBIN_PIN)


def barriers(folder):
    """Count selected-path barriers and shuffles, including out-of-line helpers."""
    def count(code, path):
        ops = [opcode(code[i]) for i in path]
        return ops.count("BAR.SYNC"), ops.count("WARPSYNC"), sum(x.startswith("SHFL.") for x in ops)

    kernels = instructions((folder/"assembly.txt").read_text(), False)
    stages = {}
    for name, code in kernels.items():
        if "8pipelineILi" in name:
            a = int(name.split("8pipelineILi")[1][0])
            fees, routes = role_paths(code)
            assert all(count(code, fee) == (0, 0, 0) for fee in fees)
            for fallback in (False, True):
                values = tuple(count(code, path) for path in routes[fallback])
                assert values == ((0, 2*int(fallback), 1),)+((1, 9 if fallback else 1, 8),)*3
                stages[a, fallback] = values
        else:
            if "6middle" in name:
                stage = "middle"
            else:
                stage = "inverse" if "ILb1E" in name else "forward"
            stages[stage] = count(code, range(code.index("EXIT")+1))
    assert stages["middle"] == (2, 0, 0)
    assert stages["forward"] == stages["inverse"] == (1, 0, 8)
    assert stages[1, False] == stages[3, False] and stages[1, True] == stages[3, True]
    return stages


@cache
def peaks(cost):
    return tuple(peak(p, cost, 0, False) for p in supports())


def fixed(before, after):
    """Compare equal role supports at zero extra bootstrap, separately per route."""
    ratios = [savings(x, y) for x, y in zip(peaks(before), peaks(after), strict=True)]
    wins = sum(gain > 0 for gain in ratios)
    return f"{wins}/352 {min(ratios):+.6f}..{max(ratios):+.6f}%"


def placement_limits(control, trial):
    """Allow up to a warp of startup on either side and independent placements."""
    for metric in ("issue", "stalls"):
        for lower, upper in (("direct", "direct"), ("both_fallback", "both_fallback"),
                             ("direct", "both_fallback")):
            estimates = []
            for paths in (control, trial):
                bounds = tuple(getattr(getattr(paths, route), metric) for route in (lower, upper))
                estimates.append(exposure(supports(), bounds, 0))
            limits = compare(*estimates)
            print(metric, lower, upper, "fixed then reassigned %", *(round(x, 6) for x in limits))


def summary(root):
    if not __debug__:
        raise RuntimeError("enable native checks")
    check_inputs(root)
    builds = {}
    reference = None
    for point in POINTS:
        for arm in ARMS:
            folder = root/f"{arm}_{point}"
            builds[arm, point] = analyze(folder)
            stages = barriers(folder)
            if reference is None:
                reference = stages
            assert stages == reference
    print("Barrier checks on all builds, tuples are BAR.SYNC, WARPSYNC, SHFL")
    print("Direct C F H I", *reference[1, False], "middle", reference["middle"])
    print("Fallback C F H I", *reference[1, True])
    print("Standalone F I", reference["forward"], reference["inverse"], "grid syncs", 129)

    print("Totals including dispatch by route:", *ROUTES)
    print("Savings vs row on the same route, fixed peak wins and range, zero extra bootstrap")
    for point in POINTS:
        for a in (1, 3):
            control = builds["row", point][a]
            for arm in ARMS:
                trial = builds[arm, point][a]
                extra = trial.direct.bytes_per_lane.visits()[1]-control.direct.bytes_per_lane.visits()[1]
                print(point, a, arm, "logical global read delta in bytes", 32*extra,
                      "direct wait sites", trial.direct.waits.visits()[1])
                for metric in ("issue", "stalls"):
                    costs = [getattr(getattr(trial, route), metric) for route in ROUTES]
                    print(metric, *(cost.visits()[1] for cost in costs))
                    if arm != "row":
                        for route, cost in zip(ROUTES, costs, strict=True):
                            original = getattr(getattr(control, route), metric)
                            gain = savings(original.visits()[1], cost.visits()[1])
                            print(" ", route, f"{gain:+.6f}%", fixed(original, cost))
                if arm == "combined":
                    placement_limits(control, trial)


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("root", type=Path)
    summary(cli.parse_args().root)
