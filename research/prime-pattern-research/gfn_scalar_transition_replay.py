"""Audit the two protected implementations and price the joint GFN campaign."""

from argparse import ArgumentParser
from contextlib import redirect_stdout, redirect_stderr
from decimal import Decimal as D, localcontext
from hashlib import sha256
import json

import gfn_dither_columns_receipt as pilot
import gfn_dither_columns_replay as budget
import gfn_scalar_joint as joint
import gfn_scalar_transition_t4 as gpu


MANIFESTS = {
    "high": "3378071d9cfae007c49e81322e449079e677185be5f21c37e3b84faa3975e594",
    "low": "243b80bcdaae3b25acbcc79551a3514d906a8aeabcb284a6ca82a361a33b3a5f",
}


def measurements(point, report):
    d, reverse = pilot.POINTS[point], int(point=="low")
    assert report["odd"]==d and report["reverse"]==reverse and report["witness"]==3
    assert report["calibration"]=="gfn-scalar-transition-"+point and not report["trial_stderr"]
    lines = report["trial"].splitlines()
    assert len(lines)==19 and lines[0]==f"DEVICE Tesla T4 7.5 D {d} W 3"
    assert lines[-1]=="PASS TRANSITION"
    for i in range(6):
        tag, idx, regs, local, shared, blocks = lines[i+1].split()
        assert (tag,idx)==("KERNEL",str(i))
        # These kernels have the same 256 threads and 16 KiB as pilot ids 9..14.
        pilot.check_kernel(f"{tag} {i+9} {regs} {local} {shared} {blocks}",i+9)
    return transition_blocks(d, reverse, lines[7:-1], report["trial_seconds"])


def transition_blocks(d, reverse, lines, trial_seconds):
    """Check the shared GMP seed, refreshes and two four-block phase traces."""
    assert len(lines) == 11
    label = f"START {pilot.prefix(d)>>384:08X} GMP 0 27 28 DAMAGE 6 4194304"
    seed, before, after, first = pilot.times(lines[0],label,4)
    draw = [pilot.times(lines[i+1],f"READY {i}",1)[0] for i in range(2)]
    wall = seed+before+after+first+sum(draw)
    export = max(seed,before,after)
    phases = [[],[]]
    bits = "".join(f"{word:048b}" for word in pilot.words(d)[:33])
    for i,line in enumerate(lines[3:]):
        block = i//2
        phase = (i%2)^(block%2)^reverse
        order = int(block in (1,2))^phase^reverse
        length = 384+int(block==3) if phase else 396
        triples = 0 if phase else bits.count("1",396*block,396*(block+1))
        label = f"MATCH {block} {phase} {order} {length} {triples}"
        six, old, new, left, right = pilot.times(line,label,5)
        wall += length*(six+old+new)+left+right
        export = max(export,left,right)
        phases[phase].append(((old,new),(left,right),order,length))
    assert wall<=1000*pilot.positive(str(trial_seconds))
    return phases,draw,max(first,*draw),export


def replay(point, attempt):
    trial = gpu.configuration(point)
    runner = gpu.gfn_t4.supervisor(trial)
    base = runner.latest(pilot.RACE/("cuda-"+trial.name),attempt)
    with redirect_stdout(None), redirect_stderr(None):
        report = gpu.gfn_t4.inspect_run(base,runner)
    manifest = sha256(json.dumps(report["source"],sort_keys=True).encode()).hexdigest()
    assert manifest==MANIFESTS[point]
    run = measurements(point,report)
    ledger = json.loads((base/"budget.json").read_bytes())
    receipt, = ledger["history"]
    assert ledger["metered"]==max(0,ledger["initial_balance"]-receipt["release_meter"]["balance"])
    print(point,base.name,"report",receipt["report_sha256"])
    print("Build/trial/received/idle seconds",*(round(t,3) for t in
          (report["build_seconds"],report["trial_seconds"],receipt["received"]-receipt["started"],
           receipt["released"]-receipt["started"])))
    print("Live checks, peak, elapsed and metered CU",len(receipt.get("meter_checks",[])),
          receipt["peak_rate"],round(ledger["elapsed_estimate"],6),ledger["metered"])
    print(report["trial"].strip())
    return run


def compare(run, original, variant="scalar"):
    phases, draws, peak_draw, _ = run
    old = new = D(0)
    prices = []
    gains = []
    for rows, baseline in zip(phases,original,strict=True):
        raw_old = budget.raw(rows,0)
        raw_new = budget.raw(rows,1)
        before = raw_old+peak_draw+rows[-1][1][0]
        after = raw_new+peak_draw+rows[-1][1][1]
        gains.append(budget.savings(before,after))
        old += before
        new += after
        peak_old = max(row[0][0] for row in rows)
        peak_new = max(row[0][1] for row in rows)
        prices.append(max(peak_new/1000,baseline*peak_new/peak_old,baseline*raw_new/raw_old))

    rows = phases[0]+phases[1]
    parts = [phases[0][i:i+2]+phases[1][i:i+2] for i in (0,2)]
    parts.extend([r for r in rows if r[2]==first] for first in (0,1))
    assert all(len(group)==4 for group in parts)
    slices = [budget.savings(budget.raw(group,0),budget.raw(group,1)) for group in parts]
    gain = budget.savings(old,new)
    draw_excess = 2*peak_draw-sum(draws)
    print("Using each transition's own draw, ms and savings %",
          old-draw_excess,new-draw_excess,round(budget.savings(old-draw_excess,new-draw_excess),7))
    print(f"Charged ms original, {variant} and block wins",round(old,7),round(new,7),
          sum(r[0][1]<r[0][0] for r in rows))
    print("Savings %, mixed, plain, overall, halves and timing orders",
          *(round(v,7) for v in (*gains,gain,*slices)))
    print("Point prices ms",*(round(x*1000,9) for x in prices))
    return gain>=1 and min(*gains,*slices)>0,prices,old,new


def window_credit():
    import gfn_window_replay as window

    count = 82+2*window.recovery.PAIRED.pairs
    products = window.ROWS+(window.grid.MIXED+window.WIDTH-1)//window.WIDTH
    saving = window.grid.MIXED*window.MULTIPLY-products*window.PRODUCT
    result = count*(D("1.10")*saving-3600)/window.YEAR
    assert count==164 and products==22_177_761 and round(result,6)==D("15.129301")
    return result


def evaluate(runs):
    _, original, draw, export = budget.prior()
    with redirect_stdout(None):
        _, earlier_draw, earlier_export = pilot.replay("high","732c55c4cb0e4203ba0c8e16aab8c7d6")
    draw, export = max(draw,earlier_draw), max(export,earlier_export)
    prices = [D(0),D(0)]
    passed = True
    old = new = D(0)
    for point,run in runs.items():
        print("Input",point)
        positive,phase,left,right = compare(run,original)
        prices = [max(a,b) for a,b in zip(prices,phase,strict=True)]
        draw = max(draw,run[2])
        export = max(export,run[3])
        old += left
        new += right
        passed &= positive
    print("Combined step prices ms and peak draw and conversion ms",
          *(round(x*1000,9) for x in prices),draw,export)
    print("Combined charged ms and saving %",old,new,round(budget.savings(old,new),7))
    if not passed or any(p>=b for p,b in zip(prices,original,strict=True)):
        print("Keep prior rates. Timing or calibration gate failed.")
        return False
    credit = window_credit()
    base = joint.reference()
    latest = joint.invoice(prices,draw,export)
    for label,(_,before),(jobs,after) in zip(("nominal","99%"),base,latest,strict=True):
        print(label,"jobs, prior and revised joint T4-years",jobs, round(before,8),round(after,8))
        before -= credit
        after -= credit
        print("With compact proof replay, before, after, saved, %, speedup",
              *(round(v,8) for v in (before,after,before-after,budget.savings(before,after),before/after)))
        budget.sensitivity(jobs,before,after)
        passed &= after<before
    return passed


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all replay checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("high")
    parser.add_argument("--low")
    args = parser.parse_args()
    with localcontext() as context:
        context.prec = 60
        runs = {point:replay(point,key) for point,key in vars(args).items() if key}
        accepted = evaluate(runs)
        print("Accepted inputs",len(runs) if accepted else 0)
