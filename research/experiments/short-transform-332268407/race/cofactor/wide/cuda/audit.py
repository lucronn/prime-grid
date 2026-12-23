"""Verify the CUDA transcript and the chain to the archived PRP and previous factoring."""
import gzip
from hashlib import sha256
import json
from math import gcd
from pathlib import Path
import re
import sys

import controller
from prepare import here, search, m, require


def validate_origin():
    archive=here.parents[1]
    raw=gzip.decompress((archive/"all-prp.csv.gz").read_bytes())
    sources=json.loads((archive/"coverage.json").read_bytes())["sources"]
    require(sha256(raw).hexdigest()==sources["all-prp.csv.gz"]["sha256"],"changed PRP archive")
    record,=[row.split(",") for row in raw.decode().splitlines() if row.startswith(f"{m.p},")]
    require(record[3:8]==["7F7891AA9317B6E5","0","1","3",""],"missing PRP evidence")
    prior=json.loads((m.prev/"audit.json").read_bytes())
    require(prior["trials"][-1]["last"]+1==search.interval(0)[0] and not prior["trials"][-1]["hits"]
            and prior["p"]==m.p and (prior["b1"],prior["b2"])==(m.controls.B1,m.controls.B2),
            "gap before CUDA run")
    info,=json.loads((archive/"effort-1000000007.json").read_bytes())["report"]["results"]
    require(info["exponent"]==m.p and info["Pm1_bound1"]==prior["b1"] and info["Pm1_bound2"]==prior["b2"],
            "published bounds differ")
    for p,mult,r in m.cases:
        q=2*p*mult*r+1
        require(71<=q.bit_length()<=77 and pow(2,p,q)==1 and r>prior["b2"]
                and m.controls.is_prime(p) and m.controls.is_prime(r) and (p*r)**2>q
                and pow(3,q-1,q)==1 and all(gcd(pow(3,(q-1)//s,q)-1,q)==1 for s in (p,r)),
                "historical control not certified")
    return dict(p=m.p,word=record[3],b1=prior["b1"],b2=prior["b2"],
                prior_sha256=m.digest(m.prev/"band.json"))


def evaluate():
    source=validate_origin()
    bill=json.loads(controller.ledger_file.read_bytes())
    history,=bill["history"]
    meter=history["release_meter"]
    require(not bill["active"] and controller.transport.idle(meter) and history["gpu"]=="T4"
            and 0<history["peak_rate"]<=controller.ceiling,"release not verified")
    log=json.loads(controller.result_file.read_bytes())
    report=log["report"]
    hashes=controller.hashes(controller.bundle())
    require(hashes==log["sources"]==history["sources"],"input manifest changed")
    if report is not None:
        require("error" not in report and report["sources"]==hashes and
                report["digest"]==sha256(log["text"].encode()).hexdigest(),"unexpected shutdown or stale output")
    lines=iter(log["text"].splitlines())
    controls=(4096,126833746),(8192,108315120),(16384,92582269),(32768,79218016)
    measured=[]
    for limit,powers in controls:
        sample=next(lines)
        speed=next(lines).replace("timed ","paired ",1)
        require(next(lines)==f"limit {limit}","wrong tuning order")
        result=m.parse([f"interval first={m.window[0]} last={m.window[1]}",sample,speed],"sample",*m.window)
        require(result["powers"]==powers and not result["divisors"],"M4 comparison differs")
        measured.append(dict(limit=limit,powers=powers,time=result["times"][0],
                             samples=result["gmp_checks"]))
    best=min(measured,key=lambda row:row["time"])
    require(next(lines)==f"selected {best['limit']}","wrong sieve selected")
    known=[next(lines) for _ in m.cases]
    control_checks=sum(int(re.search(r"powers=(\d+)",line)[1]) for line in known)
    parts=[]
    rest=list(lines)
    while rest:
        i=len(parts)
        require(rest.pop(0)==f"slice {i}","gap in CUDA slices")
        n=next((n for n,line in enumerate(rest) if line.startswith("done ")),None)
        if n is None and report is None:
            break
        require(n is not None,"incomplete CUDA interval")
        rows,marker,rest=rest[:n],rest[n],rest[n+1:]
        require(marker.startswith(f"done {i} "),"slice number changed")
        result=m.parse(known+rows,"band",*search.interval(i))
        result["wall"]=float(marker.split()[2])
        require(result["wall"]>=result["times"][0],"invalid timing")
        # The CUDA host checks with split 128-bit products rather than GMP.
        result["host_checks"]=result.pop("gmp_checks")-control_checks
        parts.append(result)
    hits=sorted(set(d for row in parts for d in row["divisors"]))
    require(parts and (report is None or hits or len(parts)==search.slices),"unexpected early stop")
    require(all(search.start<d<search.end and pow(2,m.p,d)==1 for d in hits),"invalid new divisor")
    totals=dict(slices=len(parts),lower=search.start,upper=search.start+len(parts)*search.step,
                multipliers=parts[-1]["last"]-parts[0]["first"]+1,
                counted_powers=sum(t["powers"]+t["exceptions"] for t in parts),
                exception_powers=sum(t["exceptions"] for t in parts),
                sampled_powers=sum(t["host_checks"] for t in parts),
                seconds=sum(t["wall"] for t in parts),kernel_seconds=sum(t["times"][0] for t in parts),
                divisors=hits)
    meter_summary=dict(released=history["released"],seconds=history["released"]-history["started"],
                       rate=history["peak_rate"],estimated_units=bill["elapsed_estimate"],
                       displayed_balance_change=bill["metered"],final_rate=meter["rate"],
                       assignments=meter["count"])
    return dict(source=source,report=report,sha256=m.digest(controller.result_file),meter=meter_summary,
                benchmark=measured,selected=best["limit"],controls=len(known),
                historical_checks=control_checks,parts=parts,totals=totals)


if __name__=="__main__":
    require(sys.argv[1:] in ([],["--record"]),"invalid option")
    doc=evaluate()
    if sys.argv[1:]:
        m.save(here/"audit.json",doc)
    require(doc==json.loads((here/"audit.json").read_bytes()),"saved result differs")
    print(doc["totals"])
    print(doc["meter"])
    print(doc["benchmark"])
