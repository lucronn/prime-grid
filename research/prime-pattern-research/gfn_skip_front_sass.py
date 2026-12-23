"""Compare the cooperative first-product transfers at both physical radices."""

from argparse import ArgumentParser
from collections import Counter
from contextlib import redirect_stdout
from hashlib import sha256
from pathlib import Path

import gfn_skip_divide8_sass as ordinary
import gfn_skip_front as front
import gfn_skip_late_sass as late
import gfn_skip_scale_sass as prior
from gfn_grid_t4 import top_bits
from gfn_skip_counts import CARRIES, COLUMNS, TILES, opcode, verified
from gfn_skip_placement import savings
from gfn_skip_root_stalls import controls, walk
from gfn_skip_slope_counts import target


PIN = "3c639427b442dd81742b1af224f1e5aebc40a533890a5c346f3fcc28a7f717ef"
WARPS = CARRIES+2*COLUMNS


def ring(code, arm, fallback):
    """Trace the regular roles, both sides of bootstrap and extra controls."""
    moved = arm != "late"
    grid, entry, fork = (28, 96, 103) if moved else (22, 89, 97)
    dispatch, end, carry, join = [target(code[i]) for i in (entry, entry+3, entry+5, fork)]
    branches = [i for i in range(dispatch, dispatch+24) if opcode(code[i]) == "BRA"]
    inverse, held, leave = [target(code[i]) for i in branches]
    assert join < carry < dispatch < held < inverse < end == leave
    fx, hx, ix = fees = tuple(i-dispatch+1 for i in reversed(branches))
    assert fees == ((18,16,12) if moved else (16,14,11))
    assert opcode(code[end]) == "BSYNC" and target(code[end+8]) == grid-1
    assert target(code[grid]) == grid+64
    assert target(code[grid]) == entry-3-int(moved)
    assert opcode(code[grid+9+int(not moved)]) == "BRA.CONV"

    # Both bootstrap splits are within the first warp. All predicated sites
    # issue once on its path, including the five T slots on the moved arm.
    boot = code[fork+1:join]
    gates = [i for i in range(fork+1,join) if opcode(code[i]) == "BRA"]
    assert gates == {"front":[141,285], "late":[239], "both":[147,184,197,334],
                     "middle":[141,305]}[arm]
    assert target(code[gates[-1]]) == join
    if moved:
        for gate in gates[:-1]:
            assert opcode(code[target(code[gate])]) == "BSYNC"
        split = {"front":134,"both":125,"middle":135}[arm]
        assert code[split].endswith("0xf, PT")
        if arm == "both":
            assert code[107].endswith("0x4, PT")
    sync, = [i for i in range(fork+1,join) if opcode(code[i]) == "BRA.CONV"]
    assert target(code[sync]) == sync+4 and opcode(code[sync+3]) == "CALL.REL.NOINC"
    first = len(boot)-3
    # Late fetches threadIdx.x once more on the epoch-one carry path.
    shared = carry-join+(fork-entry-7)
    assert code[join:carry].count("BAR.SYNC 0x0") == 1
    lengths = []
    for start in (carry,branches[-1]+1,held,inverse):
        pcs = walk(code,start,end,fallback)
        ops = Counter(opcode(code[i]) for i in pcs)
        column = start != carry
        assert ops["STG.E.SYS"] == (16 if column else 11)
        assert ops["SHFL.IDX"] == int(not column)
        assert ops["SHFL.BFLY"] == 8*column and ops["BAR.SYNC"] == int(column)
        if not column and arm == "front":
            assert (ops["LDS.U.64"],ops["LDS.U.128"]) == (7,2)
        lengths.append(len(pcs))
    c,f,h,i = lengths
    visits = CARRIES*(TILES*c+shared)+(CARRIES//16)*first
    visits += COLUMNS*(TILES*f+h+(TILES-1)*i)
    visits += COLUMNS*((TILES+4)*fx+hx+(TILES-1)*ix)
    visits += WARPS*(1+3*(TILES+2))

    # Compared to wings, front adds 6 launch sites, a predicate per epoch
    # and one extra leader site per grid sync. Late adds one thread-ID read
    # per warp per sync. Exclude the common polling loop on every arm.
    if moved:
        assert opcode(code[entry-1]) == "PLOP3.LUT"
        extra_per_block = 16*(6+TILES+2)+(TILES+1)
    else:
        assert code[26].endswith("SR_TID.X")
        extra_per_block = 16*(TILES+1)
    return (visits+76*extra_per_block,(c,f,f,h,i),fees,first,shared),extra_per_block


def audit(folder, arm, point, pin, *, generator=front.sources, complete=None):
    data = generator(arm,point)
    assert all((folder/name).read_bytes() == text.encode() for name,text in data.items())
    assert (folder/"exit.cu").read_text() == prior.EXIT
    pin.update(front.base.fingerprint(data).encode())
    for name in ("square.cubin","exit.cubin"):
        pin.update(sha256((folder/name).read_bytes()).digest())
    kernels = verified(folder)
    controls(folder,kernels)
    transform = {}
    for name,code in kernels.items():
        if "pipeline" in name:
            continue
        phase = "middle" if "6middle" in name else ("inverse" if "ILb1E" in name else "forward")
        transform[phase] = 0
        for group,n in ordinary.GROUPS.items():
            if arm in ("late","middle"):
                path = late.trace(code,phase,group == "S")
            else:
                path = ordinary.trace(code,phase,True,group == "S")
            transform[phase] += n*ordinary.PER_FIELD*len(path)
    assert len(transform) == 3
    boundaries = {a: v+sum(transform.values()) for a,v in prior.exits(folder,True).items()}
    result = {}
    for name,code in kernels.items():
        if "pipeline" not in name:
            continue
        a = int(name.split("ILi")[1][0])
        for helper in (False,True):
            parts,extra = ring(code,arm,helper)
            middle = transform["middle"]
            if complete is not None:
                result[a,helper] = complete(code,parts,middle)
                continue
            # A maximizing role always occurs at least 22 times. At most
            # four blocks are singletons, so a pair always sets the peak.
            low,high = prior.peaks((middle,parts))
            assert low == high
            result[a,helper] = middle+parts[0],tuple(p+2*40*extra for p in low)
            print(folder.name,a,"helpers",helper,parts[1:],middle+parts[0],boundaries[a])
    return result,boundaries


def reference(folder, scaled):
    with redirect_stdout(None):
        profiles,boundaries = prior.audit(folder,scaled)
    return {key: (mid+parts[0],prior.peaks((mid,parts))[0])
            for key,(mid,parts) in profiles.items()},boundaries


def interval(arm, bits, helper):
    profiles,boundaries = arm
    singles = bits[:-1].count("0")
    triples = len(bits)-1-singles
    edge = boundaries[1+2*int(bits[-1])]
    a,low = profiles[1,helper]
    b,high = profiles[3,helper]
    return edge+singles*a+triples*b,[edge+singles*x+triples*y for x,y in zip(low,high,strict=True)]


def compare(root, previous):
    prior.check_files(previous)
    pin = sha256()
    candidates = {}
    for arm in ("front","late"):
        for point in ("one","four"):
            candidates[arm,point] = audit(root/f"{arm}_{point}",arm,point,pin)
        assert candidates[arm,"one"] == candidates[arm,"four"]
    assert pin.hexdigest() == PIN
    for point in ("one","four"):
        control = reference(previous/f"wings_{point}",False)
        original = reference(previous/f"scaled_{point}",True)
        mixed = bin(top_bits(point))[2:][29:1613]
        assert (mixed.count("1"),mixed[-1]) == {"one":(784,"1"),"four":(796,"0")}[point]
        print("Totals and savings %, relative to prior scaled and wings, then fixed peak min/max and wins vs wings")
        for label,bits in (("mixed",mixed),("plain","0"*1537)):
            for helper in (False,True):
                old,old_peaks = interval(control,bits,helper)
                scaled,_ = interval(original,bits,helper)
                for arm in ("front","late"):
                    new,peaks = interval(candidates[arm,point],bits,helper)
                    change = list(map(savings,old_peaks,peaks))
                    print(point,label,arm,"helpers",helper,new,
                          *(round(x,7) for x in (savings(scaled,new),savings(old,new),min(change),max(change))),
                          sum(x>0 for x in change))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all assembly checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path)
    parser.add_argument("previous",type=Path)
    args = parser.parse_args()
    compare(args.root,args.previous)
