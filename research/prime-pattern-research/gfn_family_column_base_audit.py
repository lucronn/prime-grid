"""Bind the hoisted column pointers and the whole mixed-call visit comparison."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
import re

from gfn_discovery_direct_paths import target
from gfn_discovery_parity_work import role_counts
from gfn_family_column_base import MAPS, offset
from gfn_family_column_bits_audit import check_scratch, ties
from gfn_family_column_pairs_audit import EXPECTED, identify, paths, verify
from gfn_family_wide_native import column_paths, tally
from gfn_skip_counts import opcode


def port_addresses(code, path, mode, inverse):
    seq = [code[i] for i in path]
    ops = Counter(map(opcode, seq))
    assert ops["SEL"] == (24 if mode == "S" else 0)
    for op in ("LDG.E.SYS", "STG.E.SYS"):
        outer = (op == "STG.E.SYS") == inverse
        indices = [i for i, line in enumerate(seq) if line.startswith(op)]
        locations = [re.search(r"\[R(\d+)(?:\+(0x\w+))?\]", seq[i]) for i in indices]
        base, = {int(m[1]) for m in locations}
        displacements = sorted(int(m[2] or "0", 16) for m in locations)
        expected = [4096*i for i in range(16)]
        if outer and mode != "S":
            expected = [offset(i, inverse) for i in range(16)]
        assert displacements == expected
        # A repeated register name alone does not imply an invariant 64-bit pointer.
        for line in seq[indices[0]:indices[-1]]:
            dest = re.match(r"(?:@\S+ )?(\S+) (R\d+),", line)
            if dest:
                start = int(dest[2][1:])
                width = 4 if ".128" in dest[1] else 2 if ".64" in dest[1] or "WIDE" in dest[1] else 1
                assert start+width <= base or start >= base+2, (line, base)


def workload(folder, lines, times, routes):
    """Count all warp instructions for one poll at each grid synchronization."""
    rows = re.findall(r"\{([\d, ]+)\}", (folder/"gfn_family_column.inc").read_text())
    blocks = [list(map(int, row.split(","))) for row in rows]
    assert len(blocks) == 40 and all(len(row) == 143 for row in blocks)
    weights = role_counts([row[:142] for row in blocks])
    assert weights.pop("entry") == 1280
    weights["seed"] = weights.pop("B")//16
    weights["skip"] = 15*weights["seed"]
    assert weights.keys() == routes.keys() and sum(weights.values()) == 142*1280

    # First 35 lanes load single roots, the next 29 sit out, eight warps load twins.
    # Warp 1 visits both sides of the branch. Two blocks have a missing bank.
    last = routes["F"][-1]
    loop_start = target(lines[last+8])
    assert loop_start in (50, 51)
    shift = loop_start-51
    assert [target(lines[i]) for i in (6, 17, 21, 24, 32)] == [42, 42, 33, 42, 42]
    assert target(lines[loop_start+1]) == 115+shift
    barriers = [i for i, s in enumerate(lines[:115+shift]) if s == "BAR.SYNC 0x0"]
    assert barriers == [43, 65+shift, 114+shift]
    fields = [(b[-1] >> bit) & 15 for b in blocks for bit in (0, 4)]
    assert fields.count(15) == 2
    setup = 1280*(7+loop_start-42) + 80*10*(18-7) + 78*((4+9)+(4+9+3)+8*15)
    assert setup == 40902+1280*shift
    # Every epoch pays the initial test, then the loop branch or final exit.
    assert lines[last+3] == "@P0 EXIT"
    loop = 1280*(142*2 + 141*8 + 3)
    targets = [target(lines[i+shift])-shift for i in (61, 68, 102, 107, 110)]
    assert targets == [65, 109, 109, 96, 114]
    common = [*range(53, 62), *range(65, 69), 109, 110, 114]
    grid = tally([i+shift for i in 32*common + list(range(69, 103))], times)
    roles = sum(len(routes[k])*n for k, n in weights.items())
    internal = roles + setup + loop + 141*40*grid[0]
    # Fixed middle and standalone roles from the signed S build, verified separately.
    middle = 1327*45056
    standalone = (641+592)*45056 + 410*(8257*8-3) + 230*3
    return 1583*internal + 1584*middle + standalone


def audit(root, cases, modes):
    digests = sha256()
    counts = {}
    checked = 0
    for case in cases:
        ties(root/f"{case}_S", expected=8 if case == "below" else 12)
        for mode in modes:
            folder = root/f"{case}_{mode}"
            profiles, regs, code, timing = verify(folder)
            for key in sorted(profiles):
                digests.update(bytes.fromhex(profiles[key]["digest"]))
            if mode == "S":
                control = profiles
                if case == "484":
                    assert all(profiles[k]["digest"] == v for k, v in EXPECTED.items())
            assert all(profiles[k] == control[k] for k in ("K1", "K3"))
            for symbol, lines in code.items():
                key = identify(symbol)
                if key.startswith("K"):
                    continue
                routes, start = paths(lines)
                assert list(column_paths(lines)) == [routes["I"], routes["F"]]
                for label in "IF":
                    inverse = label == "I"
                    path = routes[label]
                    port_addresses(lines, path, mode, inverse)
                    checked += check_scratch(lines, start, path, mode, inverse, MAPS.get(mode, "S"))
                metrics = {k: tally(path, timing[symbol]) for k, path in routes.items()}
                total = workload(folder, lines, timing[symbol], routes)
                result = (regs[key], metrics, total)
                assert counts.setdefault(mode, result) == result
    print("Text digest", digests.hexdigest(), "scratch addresses", checked*512)
    if cases == ("484",):
        assert checked*512 == 360448
        assert digests.hexdigest() == "2936b0478fa0c59536d70420274e64e0f55aa92bdd8ac2c1dbf0bed65c204c7d"
    else:
        assert checked*512 == 229376
        assert digests.hexdigest() == "b62719e54988d9a933bd712b4e12f51744680dcae7c934760fab93976fa01fbb"
    _, base, before = counts["S"]
    assert before == 233341003838
    eligible = {}
    for mode, (regs, metrics, total) in counts.items():
        print(mode, regs, metrics["I"], metrics["F"], metrics["C"], total,
              "gross visit reduction %", round(float(100*Fraction(before-total, before)), 6))
        diff = [sum(metrics[k][i]-base[k][i] for k in "IF") for i in range(3)]
        assert total-before == 1583*45056*diff[0]
        if diff[0] < 0 and diff[2] <= 0 and all(metrics[k][1] <= base[k][1] for k in "IF"):
            eligible[mode] = diff[1], diff[0]
    print("Eligible", eligible)
    assert min(eligible, key=eligible.get) == "BP"
