"""Offline replay of the 40-block GFN rings, including all local-memory operations."""

from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from pathlib import Path
import re

import gfn_skip_scale_packed as packed
from gfn_skip_counts import instructions, opcode
from gfn_skip_divide8_sass import GROUPS, PER_FIELD, trace
from gfn_skip_root_stalls import controls, walk
from gfn_skip_scale_sass import exits
from gfn_skip_slope_counts import target


# The main loop's prologue, epoch entry and all predicated branch PCs.
# Common order is carry, retired quarter, inverse, held, column idle,
# [T only], forward/held/inverse barrier, carry idle, no bootstrap,
# non-first warp, even lanes of the first warp.
PACKED = {
    False: (158, 224, (229,231,245,249,251,599,1201,1852,2245,2249,2255,2344)),
    True: (162, 228, (233,235,252,256,258,303,670,1270,1922,2316,2320,2326,2470)),
}


def resources(folder, name, code):
    compiler = (folder/"compiler.txt").read_text()
    block, = [s for s in compiler.split("Compiling entry function '") if s.startswith(name+"'")]
    nums = tuple(map(int,re.search(r"(\d+) bytes stack frame, (\d+) bytes spill stores, (\d+) bytes spill loads", block).groups()))
    count = int(re.search(r"Used (\d+) registers", block)[1])
    assert count <= 64
    shared = 0 if "pipeline" in name else 32768
    report = (folder/"resource.txt").read_text()
    assert f"Function {name}:\n  REG:{count} STACK:{nums[0]} SHARED:{shared} LOCAL:0" in report
    stores, loads = (sum(opcode(s).startswith(op) for s in code) for op in ("STL", "LDL"))
    assert (4*stores, 4*loads) == nums[1:]
    return nums


def packed_trace(code, scaled, fallback):
    prologue, entry, pcs = PACKED[scaled]
    stop = code.index("BSYNC B0", entry)+1
    assert target(code[prologue+1]) == entry and code[prologue].startswith("ISETP.NE.AND")
    assert tuple(i for i in range(entry,stop) if code[i].startswith("@") and opcode(code[i]) == "BRA") == pcs
    assert all(opcode(s) != "BRA" for s in code[:prologue])
    if scaled:
        assert "0x41080001" in code[300] and target(code[303]) == 329
    dispatch = code.copy()
    # The unscaled triple copies its return link before clearing R19.
    # Normalize that verified copy for the common walker, retaining all PCs.
    if not scaled and code[2817] == "MOV R19, 0xb030":
        ret = target(code[2818])+4
        assert code[ret-2:ret+1] == ["IMAD.MOV.U32 R18, RZ, RZ, R19",
                                    "MOV R19, 0x0", "RET.REL.NODEC R18 0x0"]
        dispatch[ret] = "RET.REL.NODEC R19 0x0"
    for pc in range(entry,stop):
        op = opcode(code[pc])
        if op in ("BSSY", "BSYNC"):
            dispatch[pc] = "NOP"
        elif op == "BRA.CONV" and pcs[-3] < pc < target(code[pcs[-3]]):
            # Bootstrap stays converged under either regular-loop route.
            dispatch[pc] = "BRA "+code[pc].split()[-1]

    def visit(kind, epoch):
        narrow = kind == "N"
        flags = [kind in ("C","B"), kind == "-", kind == "I" and epoch < 127,
                 kind != "I" and epoch == 0, epoch < 2 or kind == "I"]
        if scaled:
            flags.append(kind == "T")
        flags += [narrow]*3 + [epoch in (0,129), epoch != 1, kind != "B", False]
        for pc, take in zip(pcs,flags,strict=True):
            dispatch[pc] = "BRA "+code[pc].split()[-1] if take else "NOP"
        path = walk(dispatch,entry,stop,fallback)
        freq = Counter(opcode(code[pc]) for pc in path)
        column = kind in ("S","T","N","I") and (epoch < 127 if kind == "I" else epoch != 1)
        carry = kind in ("C","B") and 1 <= epoch <= 128
        assert freq["STG.E.SYS"] == 16*column+11*carry
        assert freq["BAR.SYNC"] == int(column or (carry and epoch == 1))
        loads = freq["LDL"]+freq["LDL.LU"]
        return len(path), loads, freq["STL"]

    initial = (prologue, 0, sum(opcode(x) == "STL" for x in code[:prologue]))
    return initial, visit


def totals(initial, visit):
    weights = [
        (22, {"I":16, "B":1, "C":15}),
        (10, {"T":16, "B":1, "C":15}),
        (8, {"S":16, "N":8, "-":8}),
    ]
    total = peak = 1280*initial[0]
    loads, stores = 1280*initial[1], 1280*initial[2]
    for epoch, repeat in [(0,1),(1,1),(2,125),(127,2),(129,1)]:
        paths = {role: visit(role,epoch) for role in "ITSNBC-"}
        worst = 0
        for blocks, group in weights:
            cost = sum(count*paths[role][0] for role,count in group.items())
            worst = max(worst,cost)
            total += blocks*repeat*cost
            loads += blocks*repeat*sum(count*paths[role][1] for role,count in group.items())
            stores += blocks*repeat*sum(count*paths[role][2] for role,count in group.items())
        peak += 40*repeat*worst
        if epoch == 2:
            steady = tuple(paths[role] for role in "ITSNC-")
    return total, peak, loads, stores, steady


def audit(folder, scaled, pin):
    sources = packed.sources(folder.name.split("_")[-1],scaled=scaled)
    assert all((folder/k).read_text() == v for k,v in sources.items())
    for name in ("square.cubin","exit.cubin"):
        pin.update(sha256((folder/name).read_bytes()).digest())
    code = instructions((folder/"assembly.txt").read_text(), False)
    assert code == instructions((folder/"second.txt").read_text(), True)
    controls(folder,code)
    boundaries = exits(folder,scaled)
    result = {}
    for name, body in code.items():
        if "pipeline" in name:
            a = int(name.split("ILi")[1][0])
            storage = resources(folder,name,body)
            for fallback in (False,True):
                result[a,fallback] = (storage,*totals(*packed_trace(body,scaled,fallback)))
        else:
            if "6middle" in name:
                phase = "middle"
            else:
                assert resources(folder,name,body) == (0,0,0)
                phase = "inverse" if "ILb1E" in name else "forward"
            cost = sum(PER_FIELD*n*len(trace(body,phase,scaled,group=="S")) for group,n in GROUPS.items())
            if phase == "middle":
                middle = cost
            for a in boundaries:
                boundaries[a] += cost
    priced = {}
    for key,(storage,total,peak,loads,stores,steady) in result.items():
        priced[key] = (middle+total,middle+peak,loads,stores,steady,storage)
    return priced,boundaries


def compare(root):
    pin = sha256()
    for arm, scaled in (("control",False),("packed",True)):
        one = audit(root/(arm+"_one"),scaled,pin)
        assert audit(root/(arm+"_four"),scaled,pin) == one
        print(arm,"boundaries",one[1])
        for k,v in one[0].items():
            print(k,*v)
    print("Digest",pin.hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assembly checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("root", type=Path)
    compare(cli.parse_args().root)
