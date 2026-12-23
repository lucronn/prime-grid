"""Bound readiness-flag overlap at fixed flat-kernel warp visit costs."""

from argparse import ArgumentParser
from collections import Counter
from dataclasses import dataclass
from pathlib import Path

import gfn_skip_held_flags as flags
import gfn_skip_rotor_sass as native
from gfn_skip_root_stalls import supports


@dataclass(frozen=True)
class Work:
    inverse: int
    forward: int
    held: int
    carry: int
    boot: int
    inverse_pre: int
    forward_pre: int
    idle_column: int
    common: int
    middle: int


def profile(folder, helper, detail):
    """Charge all sixteen warps except the single-warp bootstrap."""
    (carry, last, forward, held, inverse), (fx, hx, ix), common, boot, shared = detail
    assert carry == last and common == 5
    code_map = native.instructions((folder/"assembly.txt").read_text(), False)
    transposes = set()
    for name, code in code_map.items():
        if "6middle" in name:
            ordinary = native.prior.front.ordinary
            middle = sum(count*ordinary.PER_FIELD*len(ordinary.trace(code, "middle", True, key == "S"))
                         for key, count in ordinary.GROUPS.items())
        if "pipeline" not in name:
            continue
        dispatch, end = native.target(code[94]), native.target(code[97])
        jumps = [i for i in range(dispatch, dispatch+24) if native.opcode(code[i]) == "BRA"]
        cuts = []
        for start in (native.target(code[jumps[0]]), jumps[-1]+1):
            pcs = native.walk(code, start, end, helper)
            cut, = [i for i, pc in enumerate(pcs) if native.opcode(code[pc]) == "BAR.SYNC"]
            assert all(native.opcode(code[j]) != "STG.E.SYS" for j in pcs[:cut])
            cuts.append(cut)
        transposes.add(tuple(cuts))
    assert transposes == {(278, 403 if helper else 323)}
    (inverse_cut, forward_cut), = transposes
    # Acquire before the inverse barrier. Release after the forward barrier.
    return Work(16*(inverse+ix), 16*(forward+fx), 16*(held+hx), 16*(carry+5),
                boot+16*(2+shared), 16*(inverse_cut+ix), 16*(forward_cut+1+fx),
                16*fx, 16*(27+5*130+5*129+130*common), middle)


def project():
    """All pieces within each role have identical weighted parent classes."""
    graph = flags.Schedule(flat=True)
    graph.build()
    nodes = list(graph.node)
    projected = {}
    for i, key in enumerate(nodes):
        assert graph.node[key] == i
        parents = {nodes[j][:2] for j in graph.parents[i]}
        assert projected.setdefault(key[:2], parents) == parents
    assert len(projected) == 641 and len(nodes) == 15392
    return projected


def scenario(cost, stress):
    """Per-tile block work. F owns the initial held inverse on this grid."""
    durations = []
    for tile in range(flags.TILES):
        slow = stress
        if stress == "alternating":
            slow = "I" if tile % 2 == 0 else "C"
        if stress in ("burst", "burst50"):
            slow = "I" if tile % 8 < 4 else "F"

        def charge(role, count):
            if slow != role:
                return count
            return count*3//2 if stress == "burst50" else count*5//4

        durations.append(dict(I=charge("I", cost.inverse), F=charge("F", cost.forward),
                              C=charge("C", cost.carry), pre=charge("I", cost.inverse_pre),
                              read=charge("F", cost.forward_pre)))
    held = cost.held*5//4 if stress == "F" else cost.held
    boot = cost.boot*5//4 if stress == "C" else cost.boot
    return durations, held, boot


def critical(graph, workload, *, early, late, fused):
    """Longest dependency path with one equally fast, independent server per block."""
    durations, held, boot = workload
    done = {}
    for (phase, tile), parents in graph.items():
        cost = durations[tile]
        if phase == "load" and tile >= 3 and tile < flags.LAST and late:
            assert ("read", tile-3) in parents
            parents = parents-{("read", tile-3)}
        if phase == "inverse" and tile >= 3 and tile < flags.LAST and late:
            parents = parents | {("read", tile-3)}
        start = max((done[p] for p in parents), default=0)
        if phase == "boot":
            finish = start+boot
        elif phase == "carry":
            finish = start+cost["C"]
            if fused and tile < flags.LAST-1:
                # Tile t may execute before I(t+1), but cannot publish until then.
                # The ordinary wait at C(t+1) becomes a redundant dependency.
                finish = max(finish, done["inverse", tile+1])
        elif phase in ("load", "inverse"):
            if tile == flags.LAST:
                duration = held if phase == "inverse" else 0
            else:
                duration = cost["pre"] if phase == "load" else cost["I"]-cost["pre"]
            finish = start+duration
        else:
            assert phase in ("read", "output")
            read = cost["read"] if early else cost["F"]
            finish = start+(read if phase == "read" else cost["F"]-read)
        done[phase, tile] = finish
    assert done["output", flags.LAST] == max(done.values())
    return max(done.values())


def epoch_rows(workload):
    durations, held, boot = workload
    rows = Counter()
    for e in range(130):
        inverse = durations[e]["I"] if e < 127 else 0
        carry = durations[e-1]["C"] if 1 <= e <= 128 else 0
        forward = durations[e-2]["F"] if e >= 2 else 0
        rows[inverse, held if e == 0 else forward, carry+(boot if e == 1 else 0)] += 1
    return rows


def placement(cost, rows):
    """Same two blocks per SM throughout. Keep the full synchronized control work."""
    pairs = {p for choices in supports() for p in choices}
    sums = Counter()
    peaks = Counter()
    for (inverse, forward, carry), repeat in rows.items():
        work = dict(I=inverse or cost.idle_column, F=forward or cost.idle_column, C=carry or 16*3)
        loads = {pair: sum(work[r] for r in pair) for pair in pairs}
        for pair in pairs:
            sums[pair] += repeat*loads[pair]
        for choices in supports():
            peaks[choices] += repeat*max(loads[p] for p in choices)
    before, lower, margins = [], [], []
    active = dict(I=127, F=129, C=128)
    for choices in supports():
        demand = {p: sums[p]+len(p)*cost.common for p in choices if p}
        total = peaks[choices]+2*cost.common
        before.append(cost.middle+40*total)
        lower.append(cost.middle+40*max(demand.values()))
        # Maximum common per-warp surcharge before even perfect packing fails.
        margins.append(min((total-v)/(16*sum(active[r] for r in p)) for p, v in demand.items()))
    assert all(b >= a for b, a in zip(before, lower, strict=True))
    return tuple(before), lower, margins


def audit(root):
    native.check_files(root)
    graph = project()
    points = [root/("flat_"+point) for point in ("one", "four")]
    one = native.prior.audit(points[0], "flat")
    assert native.prior.audit(points[1], "flat") == one
    (prices, _), details = one
    for helper in (False, True):
        detail = details[1, helper]
        assert details[3, helper] == detail
        cost = profile(points[0], helper, detail)
        assert profile(points[1], helper, detail) == cost
        print("Helper", helper, cost)
        print("Stress, epoch work, completion, early F, early F + late I, fused, placement ceiling %")
        for stress in ("fixed", "I", "C", "F", "alternating", "burst", "burst50"):
            workload = scenario(cost, stress)
            rows = epoch_rows(workload)
            synchronized = sum(max(key)*n for key, n in rows.items())
            paths = [critical(graph, workload, early=early, late=late, fused=fused)
                     for early, late, fused in ((False, False, False), (True, False, False),
                                                (True, True, False), (True, True, True))]
            assert paths[2] <= paths[1] <= paths[0] <= synchronized and paths[2] <= paths[3]
            before, lower, margins = placement(cost, rows)
            if stress == "fixed":
                assert before == prices[1, helper][1] == prices[3, helper][1]
                assert paths[2] == cost.held+cost.boot+cost.carry+128*cost.forward
                assert paths[3] == synchronized == 2*cost.inverse+128*cost.forward
                print("Uniform net visits per active warp at break-even", min(margins), max(margins))
            if stress in ("fixed", "I", "C", "F"):
                assert paths[0] == paths[1] == paths[2]
            if stress == "burst50":
                assert paths[0] > paths[1] > paths[2]
            savings = [100*(b-a)/b for b, a in zip(before, lower, strict=True)]
            print(stress, synchronized, *paths, round(min(savings), 7), round(max(savings), 7))
    for probe in (1.415535, 2.055690):
        print("128 empty grid syncs, replacement budget for 1% at 6.48 ms (us)",
              round(128*probe, 6), round(128*probe-64.8, 6))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all native and schedule checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("compiled", type=Path)
    audit(parser.parse_args().compiled)
