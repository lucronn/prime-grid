"""Recover the executed warp paths, live root words and full interval pricing."""

from argparse import ArgumentParser
from collections import Counter
from contextlib import redirect_stdout
from hashlib import sha256
from pathlib import Path
import re
from typing import NamedTuple

from gfn_discovery_direct_paths import target
from gfn_discovery_middle_reuse_sass import ROW
from gfn_discovery_parity_work import EXIT_BLOCKS
from gfn_discovery_rotated_carry import FIXED, VARIABLE
from gfn_discovery_rotated_sass import WARPS, standalone
from gfn_family_join_price import SPACING
from gfn_family_join_residue import confirm, followup, stage, trials
from gfn_family_middle_pairs_waits import CASES, forward, reverse
from gfn_fourth_accumulate_native import field_test
from gfn_fourth_anchor_link import PUBLIC
from gfn_fourth_link_cost import BASE, LENGTH, cases, interval, native, paths, profile
from gfn_skip_counts import instructions, opcode


def across_dot(body):
    """Track intact vector-load words consumed after the last wide dot product."""
    wide = [i for i, op in enumerate(body) if 500 <= i < 820 and opcode(op) == "IMAD.WIDE"]
    assert len(wide) == 72
    sources = {}
    late = set()
    for pc, line in enumerate(body):
        op = opcode(line)
        if op.startswith(("ST", "BAR", "BRA", "EXIT", "NOP", "ISETP", "PLOP")):
            continue
        operands = line.replace(".reuse", "").split(op, 1)[1].strip().split(", ")
        if pc > wide[-1] and op.startswith("IMAD"):
            for operand in operands[1:3]:
                if operand in sources:
                    late.add(sources[operand])
        match = re.fullmatch(r"(U?R)(\d+)", operands[0])
        if not match:
            continue
        moved = sources.get(operands[1]) if op in ("MOV", "R2UR", "UMOV") else None
        dst = int(match[2])
        width = 4 if ".128" in op else 2 if ".64" in op or op == "IMAD.WIDE" else 1
        for r in range(dst, dst+width):
            register = f"{match[1]}{r}"
            sources.pop(register, None)
            if pc < wide[0] and op.startswith("LDG.") and ".128.CONSTANT." in op:
                sources[register] = (pc, r)
            elif moved is not None:
                sources[register] = moved
    return len(late)


def score_path(body, control, path, join):
    """At reconvergence a wait bit may have already cleared on one path."""
    live = 0
    selected = []
    for pc in path:
        word = control[pc]
        mask = (word >> 11) & 63
        absent = mask & ~live
        if absent:
            assert pc == join
        selected.append((body[pc], word ^ (absent << 11)))
        live &= ~mask
        for shift in (5, 8):
            slot = (word >> shift) & 7
            if slot != 7:
                assert slot < 6
                live |= 1 << slot
    assert live == 0
    values, _ = forward(selected)
    original = [(body[pc],control[pc]) for pc in path]
    for index in (0, 183, 399):
        assert values[index] == reverse(original, CASES[index])
    return values


def uniform_branch(body, branch):
    """Trace the field predicate despite changes to the register allocation."""
    def locate(pattern, stop):
        result, = [(i, match) for i, line in enumerate(body[:stop])
                   if (match := re.fullmatch(pattern, line))]
        return result

    assert body[branch].startswith("@P0 BRA ") and max(VARIABLE) < min(FIXED)
    gate = body.index("PLOP3.LUT P0, PT, PT, PT, UP1, 0x80, 0x0", 0, branch)
    test = body.index(f"UISETP.GT.AND UP1, UPT, UR12, {max(VARIABLE):#x}, UPT", 0, gate)
    move, source = locate(r"R2UR UR12, (R\d+)", test)
    q = source[1]
    load = body.index(f"LDG.E.CONSTANT.SYS {q}, [UR6]", 0, move)
    addr, operands = locate(r"UIMAD\.WIDE UR6, (UR\d+), (UR\d+), UR6", load)
    field, stride = operands.groups()
    index = body.index(f"S2UR {field}, SR_CTAID.Y", 0, addr)
    width = body.index(f"UMOV {stride}, 0x433380", 0, addr)
    bank = body.index("ULDC.64 UR6, c[0x0][0x168]", 0, addr)
    for start, end, reg in ((index, addr, field), (width, addr, stride), (bank, addr, "UR6"),
                            (bank, addr, "UR7"), (addr, load, "UR6"), (addr, load, "UR7"),
                            (load, move, q), (move, test, "UR12"), (test, gate, "UP1"),
                            (gate, branch, "P0")):
        assert not any(re.match(rf"(?:@!?P\d+ )?\S+ {reg},", op) for op in body[start+1:end])


def middle(text, body, timing, fourth):
    """Trace both sides independently. Price the two paths at five and six fields."""
    end = body.index("EXIT")+1
    counts = Counter(map(opcode, body[:end]))
    assert counts["BRA"] == int(fourth)
    assert counts["BAR.SYNC"] == 2 and counts["STG.E.SYS"] == 16
    section, = [block for block in text.split("Function : ")[1:] if "middle" in block.split()[0]]
    control = [int(hi, 16) >> 41 for _, _, _, hi in ROW.findall(section)]
    assert timing == [(ctrl & 15, (ctrl >> 11) & 63) for ctrl in control]
    full = list(range(end))
    paths = [(11, full)]
    dest = None
    uniform = any(op.startswith("UISETP.GT.AND ") for op in body)
    if fourth:
        branch, = [i for i in full if opcode(body[i]) == "BRA"]
        dest = target(body[branch])
        if uniform:
            uniform_branch(body, branch)
        else:
            assert not field_test(body, branch)
        assert branch < dest < end
        paths = [(5, full), (6, full[:branch+1]+full[dest:])]
    weighted = [0]*5
    samples = 0
    stats = []
    sites = []
    for weight, path in paths:
        loads = [opcode(body[i]) for i in path if opcode(body[i]).startswith("LDG.")]
        size = sum(16 if ".128." in op else 8 if ".64." in op else 4 for op in loads)
        row = (len(path), sum(timing[i][0] for i in path), sum(bool(timing[i][1]) for i in path))
        for i, value in enumerate((*row, len(loads), 32*size)):
            weighted[i] += weight*value
        samples += weight*score_path(body, control, path, dest)
        stats.append(row)
        sites.append((len(loads),size))
    work = tuple(n*4096 for n in weighted)
    if not uniform:
        assert work == standalone(body, timing, "middle", "negate" if fourth else "reference")
    else:
        assert fourth and work[0] == 4096*(11*end-6*(dest-branch-1))
    ops = tuple(counts[k] for k in ("IADD3.X", "IMAD.HI", "IMAD.HI.U32",
                                    "IMAD.WIDE", "SHF.R.U64", "SHF.L.U64.HI", "LEA.HI"))
    return work[:3], stats, sites, across_dot(body[:end]), ops, samples


def rejected(path):
    """Confirm any resource disqualification in both listings and the ELF text."""
    log = (path/"compiler.txt").read_text()
    defects = [(name, int(store), int(load)) for name, store, load in re.findall(
        r"Function properties for (\S+)\s+\d+ bytes stack frame, (\d+) bytes spill stores, (\d+) bytes spill loads", log)
        if max(int(store),int(load))]
    if defects:
        text = (path/"assembly.txt").read_text()
        code = instructions(text, False, kernel_count=7)
        assert code == instructions((path/"second.txt").read_text(), True, kernel_count=7)
        for name, stores, loads in defects:
            rows = ROW.findall(text.split("Function : "+name)[1].split("Function : ")[0])
            image = b"".join(int(x,16).to_bytes(8, "little") for _,_,a,b in rows for x in (a,b))
            assert sum(p.read_bytes().count(image) for p in path.glob("*.cubin")) == 1
            assert stores and loads
            for op in ("STL","LDL"):
                assert any(opcode(line).startswith(op) for line in code[name])
    return defects


def audit(inputs):
    launches = list(cases())
    assert len(launches) == 8
    refs = {}
    digests = sha256()
    totals = {}
    for root, source in inputs:
        for label in stage(root, False, source):
            path = root/label
            if defects := rejected(path):
                print(label, "rejected", defects)
                continue
            family = label.split("_")[0]
            fourth = family == "public"
            carry = any(x in label for x in ("direct", "recovery", "linear"))
            with redirect_stdout(None):
                code, timing, images, dispatch = native(path)
                key, = [k for k in code if "middle" in k]
                mid, stats, loads, live, ops, delays = middle(
                    (path/"assembly.txt").read_text(),code[key],timing[key],fourth)
                if label == family or carry:
                    data, digest = profile(path)
                    assert data["middle"] == mid and digest == images[key]
                else:
                    data = refs[family][0] | {"middle":mid}
            if label == family:
                refs[family] = (data, images, dispatch, loads, delays)
            reference, hashes, schedule, reads, prior = refs[family]
            assert dispatch == schedule and images.keys() == hashes.keys()
            for k in images:
                if k == key or (carry and ("pipeline" in k or "direct_exit" in k)):
                    continue
                assert images[k] == hashes[k], (label,k)
            if carry:
                assert images[key] == hashes[key]
            for k in sorted(images):
                digests.update(bytes.fromhex(images[k]))
            values = {interval(data,n,last) for _,n,last in launches}
            cost = tuple(map(max,zip(*values)))
            totals[label] = cost
            if label == family:
                assert values == {PUBLIC if fourth else BASE}
            change = delays-prior
            stress = tuple(int((change*sign>0).sum()) for sign in (-1,1))
            if carry:
                print(label, cost, "distinct totals",len(values))
            else:
                print(label, stats, "loads", loads, "live",live, "ops",ops, "delay wins/losses",stress,cost)
            assert all(x<=a and y<=b for (x,y),(a,b) in zip(loads,reads,strict=True))
    for family in ("base","public"):
        original = totals[family]
        chain = totals[family+"_chain"]
        for tag, baseline in (("original",original),("chain",chain)):
            better = [name for name, row in totals.items() if name.startswith(family)
                      and row[0]<baseline[0] and row[1]<baseline[1] and row[2]<=baseline[2]]
            print(family,tag,sorted(better,key=lambda x: totals[x][1]))
    assert len(totals) == 33
    assert digests.hexdigest() == "2af3eb68db1865b7b97ca594efa580c0cf41fedb8be4c15710f25a5f1b2a89b7"
    print("Passing resource checks", len(totals), "instruction digest", digests.hexdigest())
    return totals


def traffic_counts(sequence):
    """Compare instruction widths, uniform operations and explicit constant references."""
    counts = Counter(opcode(line) for line in sequence)
    relevant = ("LD", "ST", "ULDC", "UIMAD.WIDE", "IMAD.WIDE")
    result = Counter({op: n for op, n in counts.items() if op.startswith(relevant)})
    for line in sequence:
        result.update(re.findall(r"c\[0x[0-9a-f]+\]", line))
    return result


def carry_traffic(code, timing, counts, direct):
    """Remove the priced signed products before comparing the other instructions."""
    traffic = {}
    for key, body in code.items():
        if "pipeline" in key:
            routes, start = paths(body)
            routes["preload"] = range(start)
        elif "direct_exit" in key:
            routes = {"short": range(body.index("@P0 EXIT")+1),
                      "exit": range(body.index("EXIT")+1)}
        else:
            continue
        for tag, indices in routes.items():
            sequence = [body[i] for i in indices]
            ops = traffic_counts(sequence)
            if tag in ("I", "F"):
                spacing = sum(timing[key][i][0] for i in indices)
                assert spacing == {"I": 1221 - 7*direct, "F": 1172 - 10*direct}[tag]
            if tag in ("C", "skip", "seed"):
                expected = 90 if direct else 77
                if tag == "seed":
                    expected += 42 if direct else 32
                assert ops.pop("IMAD.WIDE") == expected
            elif tag in ("short", "exit"):
                assert ops.pop("IMAD.WIDE") == (32 if tag == "short" else 71)+13*direct
            elif tag != "preload":
                assert ops["IMAD.WIDE"] == 0
            traffic[key, tag] = ops
    assert (counts["C"],counts["skip"],counts["seed"]) == (65024,480,32)
    assert counts["F"] == counts["I"] == sum(WARPS.values()) == 45_056
    return traffic


class LinkedResult(NamedTuple):
    costs: dict
    kernels: dict
    middle_digest: str
    dispatch: tuple
    carry: dict
    traffic: tuple
    details: tuple


def linked_result(path):
    with redirect_stdout(None):
        code, timing, images, dispatch = native(path)
        key, = [k for k in code if "middle" in k]
        body = code[key]
        mid, stats, loads, live, ops, _ = middle(
            (path/"assembly.txt").read_text(), body, timing[key], True)
        data, digest = profile(path, middle_cost=lambda b,t: mid)
        assert digest == images.pop(key)
    end = body.index("EXIT")+1
    branch, = [i for i,op in enumerate(body[:end]) if opcode(op) == "BRA"]
    short = body[:branch+1]+body[target(body[branch]):end]
    traffic = tuple(traffic_counts(group) for group in (body[:end], short))
    if traffic[0]["ULDC.64"] == 2:
        assert body[1194] == "ULDC.64 UR6, c[0x2][0x0]"
    direct = path.name.endswith(("_combined", "_restored", "_56"))
    memory = carry_traffic(code, timing, dispatch[0], direct)
    return LinkedResult(data, images, digest, dispatch, memory, traffic, (stats, loads, live, ops))


def extra_carry_products():
    """Count extra signed wide products from the direct length-five and six dots."""
    # Each exit warp uses the first matrix. Of the 65,536 resident
    # carries, 32 seed warps add 23 products instead of 13.
    return (65_536*13 + 32*10)*(LENGTH-1) + EXIT_BLOCKS*8*13


def extra_work(original, direct, trial, upper, restored):
    """Weight the two middle paths, including load traffic outside the global path."""
    changes = Counter()
    for field, old, new in zip(("S", "T"), original.traffic, trial.traffic, strict=True):
        delta = new.copy()
        delta.subtract(old)
        expected = {
            "LDG.E.U.128.CONSTANT.SYS": 1, "LDG.E.128.CONSTANT.SYS": 1,
            "LDG.E.64.CONSTANT.SYS": -4, "IMAD.WIDE": -1, "UIMAD.WIDE": 3,
            "ULDC.64": 1, "c[0x2]": -3 if field == "S" else 5,
        } if restored else {}
        assert delta == Counter(expected)
        changes.update({op: n*WARPS[field]*LENGTH for op, n in delta.items() if n})
    print("Changes per interval in middle loads, constants and wide operations", dict(changes))
    print("Additional uniform loads", changes["ULDC.64"])

    carry = extra_carry_products()
    signed = carry + changes["IMAD.WIDE"]
    uniform = changes["UIMAD.WIDE"]
    print("Extra signed and uniform wide operations", signed, uniform)
    print("Break-even extra visits and spacing per extra wide operation",
          (PUBLIC[0]-upper[0])/(signed+uniform), (PUBLIC[1]-upper[1])/(signed+uniform))
    columns = (10+7)*sum(WARPS.values())*(LENGTH-1)
    isolated = PUBLIC[1] - interval(direct.costs, 0, 3)[1] - columns
    assert isolated == 829_942_176
    print("Column and carry spacing saved, isolated break-even", columns, isolated, isolated/carry)


def check_combined(initial, second, third, fourth):
    """Require the combined binary costs to equal the sums of the independently built deltas."""
    stage(third, False, confirm())
    stage(fourth, False, confirm(True))
    launches = list(cases())
    original = linked_result(initial/"public")
    direct = linked_result(second/"public_direct_56")
    assert original.middle_digest == direct.middle_digest
    assert original.dispatch == direct.dispatch and original.carry == direct.carry
    proof = sha256()
    for label, middle_only, folder, upper in (
            ("combined", initial/"public_chain", third, (226_116_628_792, SPACING["chained"], 12_523_666_765)),
            ("restored", second/"public_share_restore", fourth, (228_056_559_928, SPACING["restored"], 12_705_332_557))):
        middle_data = linked_result(middle_only)
        assert middle_data.kernels == original.kernels
        for name in ("public","low","high","balanced"):
            control = original if name == "public" else linked_result(third/name)
            trial = linked_result(folder/(name+"_"+label))
            other = linked_result((third if label == "restored" else fourth)/
                                  (name+("_combined" if label == "restored" else "_restored")))
            assert trial.kernels == other.kernels
            if name == "public":
                assert trial.kernels == direct.kernels
            assert control._replace(kernels=original.kernels) == original
            assert trial._replace(costs=middle_data.costs, kernels=middle_data.kernels) == middle_data
            assert all(digest == control.kernels[key] for key, digest in trial.kernels.items()
                       if "columns" in key)
            for key in sorted(trial.kernels):
                proof.update(bytes.fromhex(trial.kernels[key]))
            proof.update(bytes.fromhex(trial.middle_digest))
            for _,n,last in launches:
                new = interval(trial.costs, n, last)
                left = interval(middle_data.costs, n, last)
                right = interval(direct.costs, n, last)
                assert new == tuple(a+b-c for a,b,c in zip(left,right,PUBLIC,strict=True))
                assert all(a < b for a,b in zip(new,PUBLIC,strict=True))
                saving = 396_318 if last == 1 else 0
                assert new == (upper[0], upper[1]-saving, upper[2])
        print(label, "four inputs confirmed", trial.middle_digest, trial.details, upper)
        extra_work(original, direct, trial, upper, label == "restored")
    assert proof.hexdigest() == "35f27f53d4508a3c13555d03923fbbe4e90be0be2c5da3540c373afcef4ea73e"
    print("Combined instruction digest",proof.hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Native checks require assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("initial", type=Path)
    parser.add_argument("second", type=Path)
    parser.add_argument("third", type=Path)
    parser.add_argument("fourth", type=Path)
    args = parser.parse_args()
    audit([(args.initial, trials()), (args.second, followup())])
    check_combined(args.initial, args.second, args.third, args.fourth)
