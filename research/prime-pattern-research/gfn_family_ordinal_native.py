"""Recount two linked SM75 builds from their ELF images and two disassemblers."""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import re
from struct import pack

from gfn_discovery_direct_paths import target, visit
from gfn_discovery_middle_reuse_sass import _profile, ROW, SYMBOLS
from gfn_discovery_parity_work import paths as exterior, role_counts
from gfn_family_column_base_audit import workload
from gfn_family_column_connected import EXPECTED
from gfn_family_column_ordinal import MIDDLE_DIGEST
from gfn_family_column_pairs_audit import paths
from gfn_family_ordinal_link import sources, rows, ROTATED, TABLE
from gfn_family_wide_native import tally
from gfn_skip_counts import instructions


def native(folder, scaled):
    files = sources(scaled=scaled)
    for name, expected in files.items():
        assert expected == (folder/name).read_text(), name
    listing = (folder/"assembly.txt").read_text()
    code = instructions(listing, False, kernel_count=34)
    assert code == instructions((folder/"second.txt").read_text(), True, kernel_count=34)
    resources = (folder/"resource.txt").read_text()
    compiler = (folder/"compiler.txt").read_text()
    images = [f.read_bytes() for f in folder.glob("*.cubin")]
    assert len(images)==3 and "48640 bytes cmem[3]" in compiler
    expected = b"".join(pack("<143I36x", *words)
                        for name in (ROTATED, TABLE) for words in rows(files[name]))
    assert len(expected)==48640 and sum(b.count(expected) for b in images)==1
    blocks = {s.split()[0]:s for s in listing.split("Function : ")[1:]}
    times, hashes = {}, {}
    for name, block in blocks.items():
        records = ROW.findall(block)
        assert len(records) == len(code[name])
        blob = b"".join(int(word,16).to_bytes(8,"little") for row in records for word in row[2:])
        assert any(blob in image for image in images)
        hashes[name] = sha256(blob).hexdigest()
        times[name] = [(int(hi,16)>>41 & 15, int(hi,16)>>52 & 63) for _,_,_,hi in records]
        if not any(key in name for key in ("reuse_transform","8resident","11direct_exit","16folded_transform6detail7columns")):
            continue
        m = re.search(rf"Function {name}:\s+REG:(\d+) STACK:0 SHARED:(\d+) LOCAL:0\b",resources)
        regs, shared = map(int,m.groups())
        log = compiler.split("Function properties for "+name+"\n")[1].split("Compiling entry")[0]
        assert "0 bytes stack frame, 0 bytes spill stores, 0 bytes spill loads" in log
        assert f"Used {regs} registers" in log
        if "8resident" in name:
            assert regs<=64 and shared==0
        elif "reuse_transform" in name:
            assert regs<=80 and shared==17408
        elif "columns" in name:
            assert regs<=64 and shared==32768
        else:
            assert regs<=64 and shared==7168
    return code, times, blocks, hashes


def resident(folder, lines, time, rotated):
    """Reconstruct each converged path. The rotated array is in constant slot zero."""
    first, selector = [i for i,x in enumerate(lines) if x.startswith("LDC ")]
    assert first == 12 and selector in (119, 120)
    assert ("+0x5f00]" in lines[selector]) != rotated
    # CS2R can initialize two adjacent registers with one instruction at entry.
    shift = selector-120
    if shift == -1:
        assert lines[46].startswith("CS2R ") and lines[46].endswith(", SRZ")
    assert lines[114+shift]=="BAR.SYNC 0x0" and lines[121+shift].startswith("@!P0 BRA ")
    end = target(lines[123+shift])
    assert lines[end]=="BSYNC B0" and target(lines[end+8]) == 51+shift
    column = target(lines[121+shift])
    a,b = [i for i in range(column,column+16) if " BRA " in lines[i]]
    assert "0x1, PT" in "\n".join(lines[column:a]) and "0x2, PT" in lines[b-1]
    assert target(lines[b]) == end and lines[target(lines[128+shift])]=="BSYNC B1"
    assert lines[target(lines[133+shift])]=="BSYNC B2"
    branches = {"I":[121+shift], "F":[121+shift,a], "C":[128+shift], "seed":[], "skip":[133+shift],
                "idleI":[121+shift,b], "idleC":[123+shift]}
    routes = {k:visit(lines,115+shift,end+1,jumps) for k,jumps in branches.items()}
    if not rotated:
        assert routes == paths(lines)[0]
    for key in ("I","F"):
        seq = [lines[i].split()[0] for i in routes[key]]
        assert seq.count("LDG.E.SYS")==seq.count("STG.E.SYS")==16
        assert seq.count("SHFL.BFLY")==8 and seq.count("BAR.SYNC")==1
    # Weight the exact issue distance and dependency wait bits on each path.
    data = rows((folder/(ROTATED if rotated else TABLE)).read_text())
    weights = role_counts([row[:-1] for row in data])
    assert weights.pop("entry")==1280
    weights["seed"] = weights.pop("B")//16
    weights["skip"] = 15*weights["seed"]
    active = sum((row[-1]>>shift)&15 != 15 for row in data for shift in (0,4))
    assert active==78
    counts = [0]*len(lines)
    def add(path, n):
        for i in path:
            counts[i] += n

    for key, path in routes.items():
        add(path, weights[key])
    # Setup executes in 40 blocks. Two groups of 10 warps load each block's roots.
    add(range(7),1280)
    add(range(42,51+shift),1280)
    add(range(7,18),80*10)
    add(range(18,22),active*10)
    add(range(33,42),active*2)
    add(range(22,25),active*9)
    add(range(25,33),active*8)
    add(range(51+shift,53+shift),1280*142)
    add(range(end+1,end+4),1280*142)
    add(range(end+4,end+9),1280*141)
    # One grid synchronization poll per block. Actual spins depend on timing.
    common = [*range(53,62), *range(65,69), 109, 110, 114]
    add([i+shift for i in common], 141*1280)
    add(range(69+shift,103+shift),141*40)
    totals = (sum(counts), sum(n*t[0] for n,t in zip(counts,time,strict=True)),
              sum(n for n,t in zip(counts,time,strict=True) if t[1]))
    other = workload(folder,lines,time,routes)
    fixed = 1584*1327*45056 + (641+592)*45056 + 410*(8257*8-3) + 230*3
    assert other == fixed+1583*totals[0]
    return totals, tally(routes["C"],time)


def price(folder, scaled):
    code,times,blocks,hashes = native(folder,scaled)
    mids = {}
    for label in ("both","grouped","rotated"):
        name = SYMBOLS["B"].replace("4both",f"{len(label)}{label}")
        row = _profile(blocks[name])
        assert (row["root_sectors"],row["root_bytes"])==(42,440)
        if label=="both":
            assert row["hash"]==MIDDLE_DIGEST
        extensions = sum("0x1000000," in x or "0x2000000," in x for x in code[name])
        assert extensions == (0 if label=="rotated" else 8)
        mids[label] = tuple(row[k] for k in ("visits","spacing","waits"))
        print(label, mids[label], row["hash"])
    sums = {}
    for rot in (0,1):
        suffix = f"ELb{rot}EEE"
        def select(prefix):
            name, = [key for key in code if key.startswith(prefix+suffix)]
            return name
        ends, internals = [], []
        for factor in (1,3):
            key = select(f"_ZN8resident8pipelineILi{factor}")
            if not scaled and not rot:
                assert hashes[key] == EXPECTED[f"S{factor}"]
            internals.append(resident(folder,code[key],times[key],rot))
            exit_key = select(f"_ZN11direct_exit5carryILi{factor}")
            ends.append(exterior(code[exit_key],times[exit_key]))
        assert ends[0]==ends[1] and internals[0]==internals[1]
        total, steady = internals[0]
        ports = []
        for inverse in (0,1):
            key = select(f"_ZN16folded_transform6detail7columnsILb{inverse}")
            ports.append(exterior(code[key],times[key]))
        print("Scaled, rotated, carry, dispatch, ports", scaled, rot, steady, total, ports)
        for name in (("rotated",) if rot else ("both","grouped")):
            sums[name] = tuple(1583*total[i]+45056*(1584*mids[name][i]+sum(p[i] for p in ports))+ends[0][i]
                               for i in range(3))
            print(name, sums[name])
    return sums


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable native checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("control",type=Path)
    parser.add_argument("scaled",type=Path)
    args = parser.parse_args()
    initial = price(args.control,False)
    final = price(args.scaled,True)
    assert initial["both"][0]==230_414_886_974
    for old in (initial["both"], final["both"], final["grouped"]):
        print("Change from", old, tuple(b-a for a,b in zip(old,final["rotated"],strict=True)),
              "reduction %", tuple(100*(a-b)/a for a,b in zip(old,final["rotated"],strict=True)))
