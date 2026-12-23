"""Audit zero-spill edge kernels against their 40- and 76-block controls on sm_75."""

from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from pathlib import Path

import gfn_skip_scale_edge as edge
import gfn_skip_scale_native as native
import gfn_skip_scale_sass as sass
from gfn_grid_t4 import top_bits
from gfn_skip_counts import instructions, opcode, verified
from gfn_skip_divide8_sass import GROUPS, PER_FIELD, occupancy, trace
from gfn_skip_placement import savings
from gfn_skip_root_stalls import controls, supports, walk
from gfn_skip_scale_balance import WINGS
from gfn_skip_scale_packed_sass import resources, totals
from gfn_skip_slope_counts import target


# Dispatch PCs for the two 40-block pipelines.
BRANCHES = {
    False: (75,77,95,132,152,173,184,491,1156,1863,2180,2184,2189,2278),
    True: (77,79,97,134,154,178,189,494,1157,1553,1895,2206,2210,2216,2360),
}


def check_sources(root):
    pin = sha256()
    assert {path.name for path in root.iterdir()} == {
        f"{arm}_{point}" for arm in ("control","packed") for point in native.POINTS
    }
    for folder in sorted(root.iterdir()):
        arm, point = folder.name.split("_")
        sources = edge.sources(point, scaled=arm == "packed")
        assert all((folder/name).read_bytes() == body.encode() for name, body in sources.items())
        assert (folder/"exit.cu").read_text() == sass.EXIT
        values = [folder.name, native.fingerprint(sources)]
        for name in ("square.cubin", "exit.cubin"):
            values.append(sha256((folder/name).read_bytes()).hexdigest())
        for value in values:
            pin.update((value+"\n").encode())
    assert pin.hexdigest() == "5d35d872f25b057a872a92d93e58bf45270ce756b4b5e8d1ff982d9b13c7171b"
    print("Edge source and cubin digest",pin.hexdigest())


def role_trace(code, scaled, fallback, wings):
    """Walk the prologue and complete per-epoch dispatch, leaving out grid.sync()."""
    prologue = 21 if wings else 5
    entry = target(code[prologue+1])
    assert entry == (85 if wings else 70+int(scaled))
    assert code[prologue] == "ISETP.NE.AND P0, PT, R0, RZ, PT"
    assert not any(opcode(op).startswith(("BRA","EXIT","CALL")) for op in code[:prologue])
    stop = code.index("BSYNC B0", entry)+1
    assert code[stop:stop+3] == ["IADD3 R0, R0, 0x1, RZ", "ISETP.GE.U32.AND P0, PT, R0, 0x82, PT", "@P0 EXIT"]
    assert [opcode(s) for s in code[stop+3:stop+8]] == ["VOTE.ANY","YIELD","VOTEU.ANY","LOP3.LUT","BRA.U"]
    assert target(code[stop+7]) == prologue
    if wings:
        start = target(code[88])
        pcs = (88,91,93,95,180,start+9,start+12,start+14)
        boot = 93
    else:
        pcs = BRANCHES[scaled]
        boot = pcs[-3]
    assert tuple(i for i in range(entry,stop) if code[i].startswith("@") and opcode(code[i]) == "BRA") == pcs
    if scaled:
        assert code[1552] == "ISETP.GT.AND P0, PT, R6, 0x41080000, PT"
        assert target(code[1553]) == 1579
    dispatch = code.copy()
    for pc in range(entry,stop):
        op = opcode(code[pc])
        if op in ("BSSY", "BSYNC"):
            dispatch[pc] = "NOP"
        elif op == "BRA.CONV" and boot < pc < target(code[boot]):
            # Keep the initial warp and bootstrap barrier converged.
            dispatch[pc] = "BRA "+code[pc].split()[-1]

    def visit(kind, epoch):
        narrow = kind == "N"
        idle = epoch >= 127 if kind == "I" else epoch == 1
        held = kind != "I" and epoch == 0
        # The first carry warp executes the odd-lane work and rejoins the even lanes.
        carry_flags = [epoch in (0,129), epoch != 1, kind != "B", False]
        if wings:
            flags = [kind not in ("B","C"), *carry_flags, kind == "I" and not idle, held, idle]
        else:
            flags = [kind in ("B","C"), kind == "-", idle, held, idle,
                     kind != "I" and not held, kind == "I", narrow, narrow]
            if scaled:
                flags.append(kind == "T")
            flags += [narrow, *carry_flags]
        for pc, take in zip(pcs,flags,strict=True):
            dispatch[pc] = "BRA "+code[pc].split()[-1] if take else "NOP"
        path = walk(dispatch,entry,stop,fallback)
        freq = Counter(opcode(code[pc]) for pc in path)
        column = kind in ("S","T","N","I","F") and not idle
        carry = kind in ("C","B") and 1 <= epoch <= 128
        assert freq["STG.E.SYS"]+freq["ST.E.SYS"] == 16*column+11*carry
        assert freq["BAR.SYNC"] == int(column or (carry and epoch == 1))
        if not wings and not fallback and freq["BAR.SYNC"]:
            barrier = "0x3, 0x100" if narrow else "0x1, 0x200"
            if carry:
                barrier = "0x2, 0x200"
            assert any(code[pc] == "BAR.SYNC "+barrier for pc in path)
        assert freq["SHFL.BFLY"] == 8*column and freq["SHFL.IDX"] == carry
        assert not any(op.startswith(("LDL", "STL")) for op in freq)
        return len(path), 0, 0

    # All warps pay the loop tests and termination. The five convergence
    # sites on the back edge execute only on the first 129 iterations.
    return (prologue+5*130+5*129,0,0), visit


def wings_cost(initial, visit):
    """Compare all 352 possible sets of resident block pairs on 40 SMs."""
    total = 76*16*initial[0]
    placements = supports()
    peak = [40*32*initial[0]]*len(placements)
    for epoch, repeat in [(0,1),(1,1),(2,125),(127,2),(129,1)]:
        paths = {role: visit(role,epoch)[0] for role in "IFBC"}
        work = {role: 16*paths[role] for role in "IFC"}
        work["C"] += paths["B"]-paths["C"]
        total += repeat*(22*work["I"]+22*work["F"]+32*work["C"])
        for i,pairs in enumerate(placements):
            peak[i] += 40*repeat*max(sum(work[r] for r in pair) for pair in pairs)
        if epoch == 2:
            steady = tuple(paths[role] for role in "IFC")
    return total,min(peak),max(peak),steady


def audit(folder, scaled, wings=False):
    if wings:
        code = verified(folder)
    else:
        code = instructions((folder/"assembly.txt").read_text(), False)
        assert code == instructions((folder/"second.txt").read_text(), True)
        log = (folder/"compiler.txt").read_text()
        assert log.count("0 bytes stack frame, 0 bytes spill stores, 0 bytes spill loads") == 5
        assert log.count("Used 64 registers, used 4 barriers") == 2
        source = (folder/native.ring.HEADER).read_text()
        assert "block_threads == 1024 && shared_bytes == 65536" in source
        assert "extern __shared__ Storage storage[]" in source
    controls(folder,code)
    boundaries = sass.exits(folder,scaled)
    result = {}
    for name, body in code.items():
        if "pipeline" in name:
            multiplier = int(name.split("ILi")[1][0])
            if not wings:
                assert resources(folder,name,body) == (0,0,0)
            for helper in (False,True):
                initial,visit = role_trace(body,scaled,helper,wings)
                if wings:
                    row = wings_cost(initial,visit)
                    # Earlier wings counts included one prologue site and
                    # three dispatch sites. Restore all other common and
                    # carry-only tests, including the bootstrap branch.
                    extra = 1216*(20+2*130+5*130+5*129)+512*(2*3+7+127*5)
                    assert row[0] == WINGS[multiplier,helper][1]+extra
                else:
                    total,peak,loads,stores,steady = totals(initial,visit)
                    assert loads == stores == 0
                    row = total, peak, peak, tuple(p[0] for p in steady)
                result[multiplier,helper] = row
        else:
            occupancy(folder,name)
            phase = "middle" if "6middle" in name else ("inverse" if "ILb1E" in name else "forward")
            cost = sum(PER_FIELD*n*len(trace(body,phase,scaled,group=="S")) for group,n in GROUPS.items())
            if phase == "middle":
                middle = cost
            for multiplier in boundaries:
                boundaries[multiplier] += cost
    priced = {}
    for key,(total,low,high,steady) in result.items():
        if wings:
            assert (middle,boundaries[key[0]]) == (WINGS[key][0], WINGS[key][-1])
        priced[key] = (middle+total,middle+low,middle+high,steady)
    return priced,boundaries


def price(arm, helper, bits, index):
    profiles,boundaries = arm
    total = boundaries[1+2*int(bits[-1])]
    for bit, multiplier in (("0",1),("1",3)):
        total += bits[:-1].count(bit)*profiles[multiplier,helper][index]
    return total


def compare(root, baseline):
    check_sources(root)
    sass.check_files(baseline)
    arms = {}
    for arm in ("control","packed","wings"):
        path = baseline if arm == "wings" else root
        one,four = [audit(path/f"{arm}_{point}",arm=="packed",arm=="wings") for point in native.POINTS]
        assert one == four
        arms[arm] = one
        print(arm,"boundaries",one[1])
        for key,row in sorted(one[0].items()):
            print(key,*row)
    for label,bits in (("one",bin(top_bits("one"))[2:][29:1613]),
                       ("four",bin(top_bits("four"))[2:][29:1613]),("plain","0"*1537)):
        assert (len(bits),bits.count("1"),bits[-1]) == {
            "one":(1584,784,"1"),"four":(1584,796,"0"),"plain":(1537,0,"0")}[label]
        for name,index in (("aggregate",0),("low",1),("high",2)):
            direct,alternate = (price(arms["packed"],helper,bits,index) for helper in (False,True))
            for arm in ("control","wings"):
                old,alt = (price(arms[arm],helper,bits,index) for helper in (False,True))
                ratios = [savings(x,y) for x,y in ((old,direct),(alt,alternate),(old,alternate),(alt,direct))]
                print(label,name,arm,old,direct,alt,alternate,*(round(x,6) for x in ratios))
                if arm == "control":
                    assert direct < old and alternate < alt
                else:
                    assert direct > old
                    if index == 0:
                        assert direct > alt
                        # Uniform column cut needed for a strict aggregate win.
                        active = (len(bits)-1)*2*128*352
                        print("Required direct sites per active column warp", (direct-old)//active+1)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable compilation and path checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("root", type=Path)
    cli.add_argument("baseline", type=Path)
    args = cli.parse_args()
    compare(args.root,args.baseline)
