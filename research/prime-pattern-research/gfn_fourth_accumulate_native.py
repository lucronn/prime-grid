"""Check linked SM75 running-dot and ordinary-join variants on public inputs."""
from argparse import ArgumentParser
from collections import Counter
from contextlib import redirect_stdout
from pathlib import Path
import re

from gfn_discovery_rotated_carry import FIXED, VARIABLE
from gfn_fourth_accumulate import linked, panels, rounded, variants
from gfn_fourth_accumulate_join import trials
from gfn_fourth_anchor_link import PUBLIC
from gfn_fourth_link_cost import cases, interval, native, profile, standalone
from gfn_skip_counts import opcode


# Independent reference with the middle removed, one grid poll per rendezvous.
EXTERIOR = (135_382_944_144, 294_038_217_634, 9_564_998_986)
BLOCKS = 512
WARPS_PER_BLOCK = 8
STEPS = 1584


def field_test(code, branch):
    """Recover q from the field-indexed bank and check the actual branch polarity."""
    def find(pattern, stop):
        result, = [(pc, match) for pc, line in enumerate(code[:stop])
                   if (match := re.fullmatch(pattern, line))]
        return result

    test, compare = find(r"ISETP\.(GE|GT)\.AND P0, PT, (R\d+), (0x[0-9a-f]+), PT", branch)
    op, q, limit = compare.groups()
    assert not any("P0" in s for s in code[test+1:branch])
    load, bank = find(rf"LDG\.E\.CONSTANT\.SYS {q}, \[(UR\d+)\]", test)
    assert not any(re.match(rf"(?:@!?P\d+ )?\S+ {q},", s) for s in code[load+1:test])
    address = bank[1]
    add, regs = find(rf"UIMAD\.WIDE {address}, (UR\d+), (UR\d+), {address}", load)
    field, stride = regs.groups()
    find(rf"S2UR {field}, SR_CTAID.Y", add)
    find(rf"UMOV {stride}, {hex(4404096)}", add)
    find(rf"ULDC\.64 {address}, c\[0x0\]\[0x168\]", add)
    jump = code[branch].split()[0]
    assert jump in ("@P0", "@!P0")
    threshold = int(limit, 16) + (op == "GT")
    assert threshold == max(VARIABLE)+1 <= min(FIXED)
    taken = [(prime >= threshold) == (jump == "@P0") for prime in VARIABLE+FIXED]
    assert len(set(taken[:5])) == len(set(taken[5:])) == 1 and taken[0] != taken[-1]
    return taken[0]


def trace(code, timing, mode):
    """Partition the one-arm skip or two-arm diamond into contiguous PC ranges."""
    end, = [i for i, s in enumerate(code) if opcode(s) == "EXIT"]
    assert code[end] == "EXIT"
    assert not any(opcode(s).startswith(("CALL", "RET", "JMP", "BRX", "LDL", "STL"))
                   for s in code[:end])
    forks = [i for i, s in enumerate(code[:end]) if opcode(s).startswith("BRA")]
    branch = forks[0]
    dest = int(code[branch].split()[-1], 16)//16
    assert 0 < branch < dest <= end
    corrected_jumps = field_test(code, branch)
    if len(forks) == 1:
        join = dest
    else:
        assert forks == [branch, dest-1] and code[dest-1].startswith("BRA ")
        join = int(code[dest-1].split()[-1], 16)//16
        assert dest < join <= end
    common = list(range(branch+1)) + list(range(join, end+1))
    taken = common+list(range(dest, join))
    through = common+list(range(branch+1, dest))
    assert set(taken) | set(through) == set(range(end+1))
    paths = (taken, through) if corrected_jumps else (through, taken)
    weighted = [0]*5
    histogram = Counter()
    for count, pcs in zip((5,6), paths, strict=True):
        loads = [opcode(code[i]) for i in pcs if opcode(code[i]).startswith("LDG.")]
        per_lane = sum(16 if ".128." in op else 8 if ".64." in op else 4 for op in loads)
        metrics = (len(pcs), sum(timing[i][0] for i in pcs),
                   sum(timing[i][1] != 0 for i in pcs), len(loads), 32*per_lane)
        assert metrics[3:] == ((49,16512) if count == 5 else (48,16256))
        for j, value in enumerate(metrics):
            weighted[j] += value*count
        for pc in pcs:
            histogram[opcode(code[pc])] += count
    expected = tuple(x*BLOCKS*WARPS_PER_BLOCK for x in weighted)
    assert standalone(code,timing,"middle",mode) == expected
    print("Fork, target, join, exit, corrected jumps",branch,dest,join,end,corrected_jumps)
    return tuple(weighted[:3]), histogram


def audit(original, joins):
    control = linked(panels()["public"],False)
    launches = list(cases())
    assert len(launches) == 8
    with redirect_stdout(None):
        baseline, middle_hash = profile(original/"public")
    assert all(interval(baseline,n,last) == PUBLIC for _,n,last in launches)
    public_code = public_table = public_counts = None
    for folder, arms in ((original,variants(control)), (joins,trials(control))):
        for mode, files in arms:
            dest = folder/mode
            assert all((dest/key).read_text()==content for key,content in files.items())
            assert "static_assert(sizeof(Bank)==4404096)" in files[rounded.LAYOUT]
            code, times, hashes, dispatch = native(dest)
            name, = [name for name in code if "middle" in name]
            digest = hashes.pop(name)
            weighted, counts = trace(code[name], times[name], mode)
            if mode == "public":
                assert digest == middle_hash and weighted == (14689,31589,522)
                public_code, public_table, public_counts = hashes, dispatch, counts
            else:
                assert digest != middle_hash and hashes == public_code and dispatch == public_table
            data = dict(baseline, middle=tuple(v*BLOCKS*WARPS_PER_BLOCK for v in weighted))
            actual, = {interval(data,n,last) for _,n,last in launches}
            assert actual == tuple(v+STEPS*BLOCKS*WARPS_PER_BLOCK*w
                                   for v,w in zip(EXTERIOR,weighted,strict=True))
            change = [round(100*(v/base-1),6) for v,base in zip(actual,PUBLIC,strict=True)]
            diff = {op: counts[op]-public_counts[op] for op in sorted(counts.keys() | public_counts.keys())
                    if counts[op]!=public_counts[op]}
            assert sum(diff.values()) == weighted[0]-14689
            print(mode, "middle SHA256", digest)
            print("Weighted op changes", diff)
            print(mode, "weighted, interval, change %, pass",weighted,actual,change,
                  all(actual[k]<PUBLIC[k] for k in (0,1)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the comparison checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("original",type=Path)
    cli.add_argument("joins",type=Path)
    opt = cli.parse_args()
    audit(opt.original,opt.joins)
