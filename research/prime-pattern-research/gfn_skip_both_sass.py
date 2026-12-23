"""Compare moving both outer products with full cooperative role and loop controls."""

from argparse import ArgumentParser
from collections import Counter
from contextlib import redirect_stdout
from hashlib import sha256
from pathlib import Path

import gfn_skip_both as moved
import gfn_skip_front_sass as front
import gfn_skip_scale_edge_sass as edge
from gfn_skip_counts import CARRIES, COLUMNS, TILES, opcode, verified
from gfn_skip_placement import savings
from gfn_skip_root_stalls import controls, metrics, supports, walk
from gfn_skip_slope_counts import target


PIN = "5119247a65179a284e1d3ffd929ae3e7ad8246b25e5a816034ceb93e1ae46698"
EPOCHS = ((0,1),(1,1),(2,125),(127,2),(129,1))


def price(parts, middle, *, revised, cut=0):
    """One placement persists through startup, the steady epochs and both drains."""
    _, (c, f, other, h, i), (fx, hx, ix), bootstrap, shared = parts
    assert f == other
    # Prologue, epoch test, increment and exit. The back edge runs 129 times.
    initial = (27 if revised else 21)+5*130+5*129
    total = middle+76*16*initial
    peaks = [middle+40*32*initial]*len(supports())
    common = 6 if revised else 5
    for epoch,repeat in EPOCHS:
        inv = i+ix if epoch<127 else fx
        forward = h+hx if epoch == 0 else (fx if epoch == 1 else f+fx)
        carry = 3 if epoch in (0,129) else c-cut+5
        loads = {k: 16*(common+v) for k,v in zip("IFC",(inv,forward,carry),strict=True)}
        if epoch == 1:
            loads["C"] += 16*(2+shared)+bootstrap
        total += repeat*(22*loads["I"]+22*loads["F"]+32*loads["C"])
        for j,pairs in enumerate(supports()):
            peaks[j] += 40*repeat*max(sum(loads[r] for r in pair) for pair in pairs)
    return total,tuple(peaks)


def complete(code, parts, middle):
    """Verify the common loop controls before pricing each revised path."""
    assert code[27].startswith("ISETP.NE.AND") and target(code[28]) == 92
    assert not any(opcode(s).startswith(("BRA","EXIT","CALL")) for s in code[:27])
    assert [opcode(s) for s in code[92:97]] == [
        "UISETP.GE.AND","BMOV.32.CLEAR","BSSY","PLOP3.LUT","BRA"]
    join = target(code[99])
    assert [opcode(s) for s in code[join:join+9]] == [
        "BSYNC","IADD3","ISETP.GE.U32.AND","EXIT","VOTE.ANY",
        "YIELD","VOTEU.ANY","LOP3.LUT","BRA.U"]
    assert target(code[join+8]) == 27
    result = price(parts,middle,revised=True)
    # Reconcile the earlier normalized model after removing the grid leader
    # increment. This comparison leaves all of grid.sync() outside both arms.
    common = 1216*(20+2*130+5*130+5*129)+512*(2*3+7+127*5)
    assert result[0] == middle+parts[0]+common-76*129
    print("Roles, total, low, high",parts[1],result[0],min(result[1]),max(result[1]))
    return result,price(parts,middle,revised=True,cut=1)


def control(folder):
    # The earlier reader independently walks every dispatch of the 76-block
    # control. Match aggregate and both extremes at each multiplier and route.
    with redirect_stdout(None):
        prior,boundaries = front.prior.audit(folder,False)
        checked,ends = edge.audit(folder,False,wings=True)
    assert ends == boundaries
    result = {}
    for key,(middle,parts) in prior.items():
        total,peaks = price(parts,middle,revised=False)
        assert (total,min(peaks),max(peaks)) == checked[key][:3]
        result[key] = total,peaks
    return result,boundaries


def report(label, before, after):
    old,old_peak = before
    new,new_peak = after
    changes = list(map(savings,old_peak,new_peak))
    wins = sum(x>0 for x in changes)
    adverse = savings(min(old_peak),max(new_peak))
    print(label,old,new,"aggregate, fixed peak low/high, adverse %, wins",
          *(round(x,7) for x in (savings(old,new),min(changes),max(changes),adverse)),wins)


def regular_mix(folder, arm):
    """Hardware sensitivities on regular direct paths, excluding control and startup."""
    entry, shared_bytes = {"wings": (88, 48), "both": (96, 240),
                           "middle": (96, 152), "raw": (94, 200)}[arm]
    with redirect_stdout(None):
        kernels = verified(folder)
    schedule = controls(folder,kernels)
    middle = Counter()
    rows = {}

    def measure(name, pcs):
        code = kernels[name]
        ops = Counter(opcode(code[i]) for i in pcs)
        values = metrics(code,schedule[name],pcs)
        row = Counter(dict(zip(("sites","distance","wait","loads","bytes"),values,strict=True)))
        row["wide"] = ops["IMAD.WIDE"]+ops["IMAD.WIDE.U32"]
        row["shared read"] = sum(ops[k]*w for k,w in
                                 (("LDS.U",4),("LDS.U.64",8),("LDS.U.128",16)))
        assert all(k in ("LDS.U","LDS.U.64","LDS.U.128") for k in ops if k.startswith("LDS"))
        return row

    def add(row, part, n):
        for key,value in part.items():
            row[key] += value*n

    for name,code in kernels.items():
        if "6middle" in name:
            for first,n in ((True,6),(False,5)):
                if arm == "middle":
                    pcs = front.late.trace(code,"middle",first)
                else:
                    pcs = front.ordinary.trace(code,"middle",arm in ("both", "raw"),first)
                add(middle,measure(name,pcs),n*front.ordinary.PER_FIELD)
        if "pipeline" not in name:
            continue
        a = int(name.split("ILi")[1][0])
        dispatch,end,carry = (target(code[entry+k]) for k in (0,3,5))
        br = [i for i in range(dispatch,dispatch+24) if opcode(code[i]) == "BRA"]
        inverse,held,leave = (target(code[i]) for i in br)
        assert leave == end
        row = Counter()
        for start,n in ((carry,CARRIES*TILES),(br[-1]+1,COLUMNS*TILES),
                        (held,COLUMNS),(inverse,COLUMNS*(TILES-1))):
            part = measure(name,walk(code,start,end,False))
            if start == carry:
                assert part["shared read"] == shared_bytes
            add(row,part,n)
        rows[a] = row
    assert middle["sites"] > 0 and rows.keys() == {1,3}
    for row in rows.values():
        row.update(middle)
        for key in ("bytes","shared read"):
            row[key] *= 32
    return rows


def compare(root, previous):
    pin = sha256()
    front.prior.check_files(previous)
    tests = {}
    for arm in ("both","middle"):
        for point in ("one","four"):
            tests[arm,point] = front.audit(root/f"{arm}_{point}",arm,point,pin,
                                           generator=moved.sources,complete=complete)
        assert tests[arm,"one"] == tests[arm,"four"]
    assert pin.hexdigest() == PIN
    for arm in ("wings","both","middle"):
        where = previous if arm == "wings" else root
        rates = [regular_mix(where/f"{arm}_{point}",arm) for point in ("one","four")]
        assert rates[0] == rates[1]
        print(arm,"regular direct mix",rates[0])
    for point in ("one","four"):
        base = control(previous/f"wings_{point}")
        mixed = bin(front.top_bits(point))[2:][29:1613]
        assert (mixed.count("1"),mixed[-1]) == {"one":(784,"1"),"four":(796,"0")}[point]
        for label,bits in (("mixed",mixed),("plain","0"*1537)):
            old = front.interval(base,bits,False)
            for arm in ("both","middle"):
                data,edges = tests[arm,point]
                current = {k:v[0] for k,v in data.items()},edges
                prefix = f"{point} {label} {arm}"
                direct = front.interval(current,bits,False)
                helper = front.interval(current,bits,True)
                report(prefix+" direct",old,direct)
                report(prefix+" helpers",front.interval(base,bits,True),helper)
                report(prefix+" revised helpers only",old,helper)
                if arm == "both":
                    cut = {k:v[1] for k,v in data.items()},edges
                    report(prefix+" hypothetical −1",old,front.interval(cut,bits,False))
                    losing = Counter(("II" in pairs,"CC" in pairs) for pairs,b,n in
                                     zip(supports(),old[1],direct[1],strict=True) if n>=b)
                    assert not losing,losing


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable pinned native checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("root",type=Path)
    cli.add_argument("previous",type=Path)
    args = cli.parse_args()
    compare(args.root,args.previous)
