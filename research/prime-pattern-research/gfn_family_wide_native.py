"""Offline sm_75 resource and direct warp-path screen for the rebracketed transform."""

from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from pathlib import Path
import re

from gfn_discovery_direct_paths import target, visit
from gfn_family_wide_signed import MODES, trials
from gfn_skip_counts import instructions, opcode
from gfn_skip_root_stalls import controls


TEXT = {
    "S": "bf3130b092d02a76577cef592bda2770660b4fdc350b63e4acae43e370c1d6c6",
    "W": "bf876dc3549fd24360c4eae8ada2a73f98448570aae6b96350e425ba14eba76e",
    "W1": "2962cf2146ae87a86b4d5ebfee6fd809901aed66727de5381c8e4e17b19e06e3",
}


def read(folder, *, kernel_count=7):
    text = (folder/"assembly.txt").read_text()
    code = instructions(text, False, kernel_count=kernel_count)
    assert code == instructions((folder/"second.txt").read_text(), True, kernel_count=kernel_count)
    timing = controls(folder, code)
    log = (folder/"compiler.txt").read_text()
    resources = (folder/"resource.txt").read_text()
    digest = sha256()
    for body in sorted(text.split("Function : ")[1:]):
        name = body.split()[0]
        words = re.findall(r"/\* 0x([0-9a-f]{16}) \*/", body)
        assert len(words)==2*len(code[name])
        digest.update("".join(words).encode())
    print(folder.name, "native text", digest.hexdigest())
    usage = {}
    for name in code:
        reg, stack, shared, local = map(int, re.search(
            rf"Function {name}:\s+REG:(\d+) STACK:(\d+) SHARED:(\d+) LOCAL:(\d+)", resources).groups())
        resource = log.split("Function properties for "+name+"\n")[1].split("Compiling entry")[0]
        frame, stores, loads = map(int, re.search(
            r"(\d+) bytes stack frame, (\d+) bytes spill stores, (\d+) bytes spill loads", resource).groups())
        assert local==0 and stack==frame and reg==int(re.search(r"Used (\d+) registers",resource)[1])
        usage[name] = reg, shared, frame, stores, loads
    return code, timing, usage, digest.hexdigest()


def column_paths(code):
    # Select the steady epoch after the common barrier. The warp takes
    # the ordinary hardware shuffle route at any divergence guard.
    entry = max(i for i,s in enumerate(code) if s.startswith("LDC "))+1
    start = max(i for i in range(entry) if code[i]=="BAR.SYNC 0x0")+1
    assert code[entry].startswith("@!P0 BRA ")
    end = target(code[entry+2])
    assert code[end]=="BSYNC B0" and opcode(code[end+3])=="EXIT"
    assert "0x8e" in code[end+2] and opcode(code[end+8])=="BRA.U"
    first = target(code[entry])
    forward, idle = [i for i in range(first,first+18) if opcode(code[i])=="BRA"]
    assert "0x1, PT" in "\n".join(code[first:forward]) and "0x2, PT" in code[idle-1]
    assert code[forward].startswith("@!P0 ") and target(code[idle])==end
    for taken in ([entry],[entry,forward]):
        path = visit(code,start,end+1,taken)
        ops = Counter(opcode(code[i]) for i in path)
        assert ops["LDG.E.SYS"]==ops["STG.E.SYS"]==16 and ops["BAR.SYNC"]==1
        yield path


def middle_paths(code):
    stop = code.index("EXIT")
    assert code.count("EXIT")==1
    branches = [i for i,s in enumerate(code[:stop]) if opcode(s)=="BRA" and s.startswith("@")]
    if not branches:
        assert not any(opcode(s)=="BRA" for s in code[:stop])
        yield list(range(stop+1))
        return
    front, load, store = branches
    assert code[front].startswith("@!P0 ") and all(code[i].startswith("@P0 ") for i in (load,store))
    # P is a permutation of block indices. The first choice is P bit 1.
    # The other two branches both use threadIdx.x >= 256.
    assert any(re.search(r"LOP3.LUT U?P0, .*0x2, U?RZ, 0xc0",s) for s in code[:front])
    check, = [s for s in code if s.startswith("ISETP.GT.AND P0, PT,")]
    tid = re.search(r"PT, (R\d+), 0xff, PT", check)[1]
    assert "S2R "+tid+", SR_TID.X" in code[:front]
    for direction in ([],[front]):
        for side in ([],[load,store]):
            path = visit(code,0,stop,direction+side)+[stop]
            ops = Counter(opcode(code[i]) for i in path)
            assert ops["SHFL.BFLY"]==16 and ops["BAR.SYNC"]==2
            yield path


def tally(path, timing):
    return len(path), sum(timing[i][0] for i in path), sum(timing[i][1]!=0 for i in path)


def profile(folder):
    code, timing, usage, digest = read(folder)
    columns = []
    for name, body in code.items():
        if "middle" in name:
            resources = usage[name]
            paths = [tally(path,timing[name]) for path in middle_paths(body)]
            middle = tuple(sum(values)/len(paths) for values in zip(*paths,strict=True))
        else:
            assert usage[name][2:]==(0,0,0)
            if "pipeline" in name:
                columns.append(tuple(tally(path,timing[name]) for path in column_paths(body)))
                assert usage[name][0]<=64
    assert len(columns)==2 and columns[0]==columns[1]
    work = tuple(map(sum, zip(*columns[0],middle,strict=True)))
    print("Columns, middle paths, middle usage, mean and total",columns[0],paths,resources,middle,work)
    return resources, work, digest


def audit(root):
    trials(root,False)
    baseline = None
    for arm in MODES:
        resources, work, digest = profile(root/arm)
        assert digest==TEXT[arm]
        if baseline is None:
            baseline = work
        else:
            print("Change per square",tuple(int((y-x)*45056) for x,y in zip(baseline,work,strict=True)))
            assert resources[2:]!=(0,0,0) or resources[0]>64
            assert work[0]>baseline[0] and work[1]>baseline[1]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable native checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    audit(parser.parse_args().root)
