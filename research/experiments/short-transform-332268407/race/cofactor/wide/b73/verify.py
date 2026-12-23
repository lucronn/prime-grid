"""Recheck the bounded T4 run against the saved parent and exact interval counts."""
from hashlib import sha256
from math import isclose
import json
import re
import sys

import launch
from launch import counts, controller, here, interval, m, prior, require

def plan(lo,hi):
    _,_,blocks,positions,max_m=counts.lookup(lo,hi)
    return dict(blocks=blocks,positions=positions,max_m=max_m,block_width=8192)

def compare(rows):
    timings=[]
    trials=[]
    for first in (m.window[0],interval(0)[0]):
        last=first+5499999999
        for limit,expected in ((4096,126833746),(8192,108315120),(16384,92582269)):
            results=[]
            sample=None
            for i,mode in enumerate((0,1,1,0)):
                if i<2:
                    check=next(rows)
                    require(check.startswith("sample "),"missing host sample")
                    if i==0:
                        sample=check
                    else:
                        require(sample.split(" seconds=")[0]==check.split(" seconds=")[0],
                                "sample powers differ")
                line=next(rows)
                require(line.startswith("bench "),"missing timed sample")
                result=m.parse([f"interval first={first} last={last}",sample,
                    line.replace("bench ","paired ",1)],"sample",first,last)
                results.append(result)
            summary,=re.findall(r"^timing limit=(\d+) original=(\S+) packed=(\S+)$",next(rows))
            require(int(summary[0])==limit and all(r["powers"]==results[0]["powers"]
                and r["divisors"]==results[0]["divisors"] for r in results),"different sieve results")
            totals=[float(v) for v in summary[1:]]
            for i in (0,1):
                require(isclose(totals[i],results[i]["times"][0]+results[3-i]["times"][0],rel_tol=1e-8),
                        "totals differ")
            if first==m.window[0]:
                require(expected==results[0]["powers"] and not results[0]["divisors"],"control mismatch")
            else:
                trials.extend((elapsed,limit,mode) for mode,elapsed in enumerate(totals))
            timings.append(dict(first=first,limit=limit,powers=results[0]["powers"],original=totals[0],
                 packed=totals[1],ratio=totals[0]/totals[1],hits=results[0]["divisors"]))
    _,best,mode=min(trials)
    require(next(rows)==f"selected {best} {mode}","wrong kernel choice")
    return timings,best,mode

def evaluate():
    bundle=launch.inputs()
    ledger=json.loads((here/"budget.json").read_bytes())
    runtime,=ledger["history"]
    require(ledger["active"] is None and controller.transport.idle(runtime["release_meter"])
            and runtime["gpu"]=="T4" and 0<runtime["peak_rate"]<=controller.ceiling,"release not verified")
    record=json.loads((here/"result.json").read_bytes())
    report=record["report"]
    require(controller.hashes(bundle)==record["sources"]==runtime["sources"],"changed program")
    if report is not None:
        require(report["sources"]==record["sources"] and
                report["digest"]==sha256(record["text"].encode()).hexdigest(),"incomplete report")
    m.schedule=plan
    m.exceptions=lambda lo,hi: counts.lookup(lo,hi)[:2]
    rows=iter(record["text"].splitlines())
    timings,limit,mode=compare(rows)
    known=[next(rows) for _ in m.cases]
    checks=sum(int(re.search(r"powers=(\d+)",line)[1]) for line in known)
    parts=[]
    hits=[]
    for row in rows:
        i=len(parts)
        require(not hits and row==f"slice {i}","noncontiguous intervals")
        block=[]
        for line in rows:
            if line.startswith("done "):
                require(line.startswith(f"done {i} "),"incorrect completion")
                values=m.parse(known+block,"band",*interval(i))
                values["sampled"]=values.pop("gmp_checks")-checks
                values["wall"]=float(line.split()[2])
                require(values["sampled"]>0 and values["wall"]>=values["times"][0],"invalid samples")
                parts.append(values)
                hits.extend(values["divisors"])
                break
            block.append(line)
    require(parts and (hits or len(parts)==16 or report is None),"unexpected stop")
    require(all(row["hits"]==[q for q in hits if 0<=(q-1)//(2*m.p)-row["first"]<5500000000]
            for row in timings if row["first"]==interval(0)[0]),"benchmark divisor differs")
    lo,hi=parts[0]["first"],parts[-1]["last"]
    require((lo,hi)==m.controls.interval(1<<72,(1<<72)+(len(parts)<<68)),"interval mismatch")
    require(all(pow(2,m.p,d)==1 and (d-1)%(2*m.p)==0 for d in hits),"incorrect divisor")
    total={k:sum(r[k] for r in parts) for k in ("positions","blocks","powers","exceptions","sampled","wall")}
    total["loop"]=sum(r["times"][0] for r in parts)
    total["all_powers"]=total["powers"]+total["exceptions"]
    return dict(p=m.p,previous_sha256=m.digest(prior/"audit.json"),result_sha256=m.digest(here/"result.json"),
                first=lo,last=hi,upper=(1<<72)+(len(parts)<<68),controls=len(known),checks=checks,
                timing=timings,selected=dict(depth=limit,packed=bool(mode)),slices=parts,totals=total,
                hits=hits,estimated_units=ledger["elapsed_estimate"],rate=runtime["release_meter"]["rate"],
                assignments=runtime["release_meter"]["count"])

if __name__=="__main__":
    result=evaluate()
    if sys.argv[1:]==["--record"]:
        with (here/"audit.json").open("x") as f: json.dump(result,f,indent=2)
    require(result==json.loads((here/"audit.json").read_bytes()),"evidence changed")
    print({k:v for k,v in result.items() if k not in ("timing","slices")})
    print([(x["first"],x["limit"],round(x["ratio"],4)) for x in result["timing"]])
