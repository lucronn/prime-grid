"""Check the T4 memory and synchronization paths of three archived signed kernel pairs."""

from argparse import ArgumentParser
from collections import Counter
from contextlib import redirect_stdout
from pathlib import Path
import re

from gfn_discovery_centered_native import BINARIES
from gfn_discovery_direct_paths import roles
from gfn_discovery_parity_work import EXIT_BLOCKS, schedule, slice_work, trial_costs
import gfn_discovery_signed_branch as branch
from gfn_discovery_torus_native import verify_digest
from gfn_skip_counts import MIDDLE, opcode
from gfn_skip_root_stalls import LOAD_BYTES


STEPS = 1584
MODES = ("skipped", "middle", "exact", "product", "shared")
PAIRS = [(m, m) for m in MODES[:3]] + [(m, "shared") for m in ("skipped", "middle", "product")]
TRANSFORM = ("F", "I", "endF", "endI", "middle")
BLOCK_BARRIERS = 141*40*(STEPS-1)


def duplicate(role, body):
    """Locate the fourth-word reread and check the vector uses the same address."""
    offset = 0x20000 if role == "middle" else 0
    pattern = rf"LDG\.E\.SYS R\d+, \[R(\d+)\+{hex(offset+12)}\]"
    scalar, = [i for i, line in enumerate(body) if re.fullmatch(pattern, line)]
    base = int(re.fullmatch(pattern, body[scalar])[1])
    address = f"[R{base}" + (f"+{hex(offset)}]" if offset else "]")
    vector, = [i for i, line in enumerate(body)
               if line.startswith("LDG.E.128.SYS ") and line.endswith(address)]
    low, high = sorted((scalar, vector))
    for line in body[low:high]:
        # The short span contains only scalar register writes and vector loads.
        assert opcode(line) in ("LDS.U", "LOP3.LUT", "IADD3", "IMAD.HI",
                                "LDG.E.SYS", "LDG.E.128.SYS")
        dest = int(line.split()[1].strip("R,"))
        width = 4 if opcode(line) == "LDG.E.128.SYS" else 1
        assert dest+width <= base or dest > base+1


def sectors():
    """Count 32-byte sectors for the additional scalar loads, per warp before cache."""
    rows = 2+32+512+8192
    first = 8*(131072+3*rows+10-14*rows)
    assert 2831232 % 32 == 0  # Bank stride
    for base, inverse in ((32, False), (8192, True)):
        plane = 7*((base-2)//15)+int(inverse)*base
        start = first+16*plane
        assert start == (0x73380 if inverse else 0x44580)
        # second = 32 + lane/16, sub = 16*row + lane/16
        for i in range(0, base, 2):
            touched = {(start+16*(i+lane//16)+12)//32 for lane in range(32)}
            assert len(touched) == 1


def memory(body):
    ops = Counter(map(opcode, body))
    return Counter({op: n for op, n in ops.items() if op.startswith(
        ("LD", "ULD", "ST", "ATOM", "CCTL", "BAR", "ERRBAR", "MEMBAR", "BSYNC", "WARPSYNC", "SHFL"))})


def protocol(body, timing, *, offset=0):
    """Price a successful cooperative barrier once, and a further spin separately."""
    body, timing = body[offset:], timing[offset:]
    for site, branch, dest in ((9, "@!P0 BRA", 74), (18, "BRA.CONV", 22),
                               (25, "@P0 BRA", 68), (61, "@!P0 BRA", 68),
                               (66, "@!P0 BRA.U", 55), (69, "BRA.CONV", 73)):
        assert body[site] == f"{branch} {16*(dest+offset):#x}"
    common = [*range(10, 19), *range(22, 26), 68, 69, 73]
    converged = 32*common+list(range(26, 62))
    spin = [*range(62, 67), *range(55, 62)]

    def costs(path):
        return len(path), sum(timing[i][0] for i in path), sum(bool(timing[i][1]) for i in path)

    assert costs(spin) == (12, 50, 1)
    assert memory([body[i] for i in spin])["LD.E.STRONG.GPU"] == 1
    counts = memory([body[i] for i in converged])
    assert counts["BAR.SYNC"] == 64 and counts["BSYNC"] == 32
    assert counts["ATOM.E.ADD.STRONG.GPU"] == counts["LD.E.STRONG.GPU"] == 1
    return counts, costs(converged)


def trace(code, times, multiplier, mode, weights, table):
    """Decode warp visits for both ends, every scheduled role and the repeated middle."""
    paths = {}
    for name, body in code.items():
        if "pipelineILi"+str(multiplier) in name:
            for role, indices in roles(body, False).items():
                paths[role] = [body[i] for i in indices]
            poll, cost = protocol(body, times[name])
            assert times[name][16] == ((4, 2) if mode == "product" else (5, 2))
        elif "columns" in name:
            paths["endI" if "ILb1" in name else "endF"] = body[:body.index("EXIT")+1]
        elif "direct_exit" in name and f"ILi{multiplier}" in name:
            paths["full"] = body[:body.index("EXIT")+1]
            paths["short"] = body[:body.index("@P0 EXIT")+1]
        elif "middle" in name:
            # trial_costs verifies the middle profile. These images are fully unrolled.
            paths["middle"] = body[:body.index("EXIT")+1]
            assert len(paths["middle"]) == table["middle"][0]
    assert paths.keys() == weights.keys()
    assert sum(len(body)*weights[k] for k, body in paths.items()) == slice_work(table, STEPS, "sum")[0]
    for role in TRANSFORM:
        assert not any(line.startswith("@") and memory([line]) for line in paths[role])
        if mode != "skipped" and role in ("F", "endF", "middle"):
            duplicate(role, paths[role])
    return {role: memory(body) for role, body in paths.items()}, poll, cost


def image(root, case, mode):
    folder = root/(case+"_"+mode)/"parity"
    pinned = BINARIES if mode == "skipped" else branch.IMAGES
    digest = verify_digest(folder, pinned[case, mode])
    code, times = branch.native.inspect(folder, expected_digest=digest)
    table, _ = trial_costs(folder, code, times)
    counts = schedule(folder)
    counts["seed"] = counts.pop("B")//16
    counts["skip"] = 15*counts["seed"]
    weights = {k: v*(STEPS-1) for k, v in counts.items()}
    weights.update(endF=MIDDLE, endI=MIDDLE, middle=STEPS*MIDDLE, full=8*EXIT_BLOCKS-3, short=3)
    a, b = [trace(code, times, mult, mode, weights, table) for mult in (1, 3)]
    assert a == b
    return *a, weights, table


def audit(root):
    sectors()
    with redirect_stdout(None):
        branch.stage_cases(root, False, MODES, branch.variant)
        first, second = [{m: image(root, case, m) for m in MODES} for case in branch.CASES]
    assert first == second
    control, poll, cost, weights, table = first["skipped"]
    assert cost == (548, 2211, 71)
    for mode, (paths, barrier, price, schedule_weights, _) in first.items():
        assert barrier == poll and schedule_weights == weights
        assert price == ((548, 2179, 71) if mode == "product" else cost)
        for role, histogram in paths.items():
            expected = control[role].copy()
            if mode != "skipped" and role in ("F", "endF", "middle"):
                expected["LDG.E.SYS"] += 1
            if mode in ("exact", "shared") and role == "endI":
                expected["ULDC.64"] += 1
            assert histogram == expected, (mode, role, histogram-expected, expected-histogram)
    reference = slice_work(table, STEPS, "sum")[1]+BLOCK_BARRIERS*cost[1]
    for col, mid in PAIRS:
        paths, _, price, _, columns = first[col]
        combined = dict(paths, middle=first[mid][0]["middle"])
        totals = Counter({op: n*BLOCK_BARRIERS for op, n in poll.items()})
        reads = 0
        for role, histogram in combined.items():
            totals.update({op: n*weights[role] for op, n in histogram.items()})
            if role in TRANSFORM:
                reads += weights[role]*32*sum(LOAD_BYTES[op]*n for op, n in histogram.items()
                                              if op.startswith("LDG."))
        global_loads = sum(n for op, n in totals.items() if op.startswith("LDG."))
        if col == mid == "skipped":
            print("Control whole-call warp sites with one poll", dict(sorted(totals.items())))
            base_loads, base_reads = global_loads, reads
        extra = global_loads-base_loads
        assert reads-base_reads == extra*32*4
        spacing = slice_work(columns, STEPS, "sum", first[mid][4]["middle"])[1]+BLOCK_BARRIERS*price[1]
        print(col, mid, "LDG sites, transform read bytes, extra LDG sites and sector bytes,",
              "ULDC.64 sites, one-poll spacing and saving %", global_loads, reads, extra,
              32*extra, totals["ULDC.64"], spacing,
              round(100*(1-spacing/reference), 6))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all archive checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path, required=True)
    audit(cli.parse_args().archive)
