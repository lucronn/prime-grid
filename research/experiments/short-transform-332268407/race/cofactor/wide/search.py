"""Run one guarded slice of the P-1 complement or verify existing receipts."""
import gzip
from hashlib import sha256
import json
from math import gcd
from pathlib import Path
import sys

import measure as m
from measure import controls, digest, here, p, prev, require, stride

start=1<<70
step=1<<68
end=1<<72
slices=(end-start)//step


def interval(i):
    require(0<=i<slices,"outside the measured range")
    lo=start+i*step
    return controls.interval(lo,lo+step)


def check_inputs():
    parent=here.parent
    archive=parent/"all-prp.csv.gz"
    raw=gzip.decompress(archive.read_bytes())
    sources=json.loads((parent/"coverage.json").read_bytes())["sources"]
    require(sha256(raw).hexdigest()==sources[archive.name]["sha256"],"PRP archive mismatch")
    line,=[x for x in raw.decode().splitlines() if x.startswith(str(p)+",")]
    require(line.split(",")[3:8]==["7F7891AA9317B6E5","0","1","3",""],"missing base-3 result")
    bounds=json.loads((parent/"effort-1000000007.json").read_bytes())["report"]["results"]
    require(len(bounds)==1 and bounds[0]["exponent"]==p and
            (bounds[0]["Pm1_bound1"],bounds[0]["Pm1_bound2"])==(controls.B1,controls.B2),
            "wrong prior P-1 bounds")
    previous=json.loads((prev/"audit.json").read_bytes())
    require(previous["trials"][-1]["last"]+1==interval(0)[0] and not m.old["divisors"],
            "gap in previous result")
    require(interval(slices-1)[1]<controls.B1**2,"more than one large prime possible")
    for exponent,multiplier,r in m.cases:
        q=2*exponent*multiplier*r+1
        require(71<=q.bit_length()<=77 and r>controls.B2 and controls.is_prime(exponent)
                and controls.is_prime(r) and pow(2,exponent,q)==1, "bad positive control")
        # Pocklington using the known part exponent*r of q-1.
        require((r*exponent)**2>q and pow(3,q-1,q)==1 and
                all(gcd(pow(3,(q-1)//s,q)-1,q)==1 for s in (r,exponent)),"control is not certified")
    checks=json.loads((here/"checks.json").read_bytes())
    require(checks["positive_controls"]==len(m.cases) and checks["per_kernel"]==sum(checks["by_bits"].values())
            and all(checks["sources"][name+".cl"]==digest(here/(name+".cl")) for name in m.methods),
            "CPU control results differ")
    data=json.loads(m.benchmark.read_bytes())
    require(data["summary"]==m.verify(data),"invalid comparison")
    inputs=[Path(__file__),m.benchmark,archive,prev/"audit.json",parent/"coverage.json",here/"checks.json"]
    return {path.name:digest(path) for path in inputs},data["summary"]["winner"]


def ledger():
    inputs,config=check_inputs()
    previous=digest(prev/"band.json")
    rows=[]
    for i,path in enumerate(sorted(here.glob("slice-*.json"))):
        require(path==here/f"slice-{i:02d}.json","missing interval")
        record=json.loads(path.read_bytes())
        require(record["previous"]==previous and record["sources"]==inputs,"invalid input chain")
        trial=record["trial"]
        require(trial["mode"]=="band" and trial["config"]==config,"wrong settings")
        result=m.parse(trial["lines"],"band",*interval(i))
        require(trial["result"]==result and trial["wall"]>=result["times"][0],"wrong timing or coverage")
        if i:
            require(rows[-1]["last"]+1==result["first"],"gap")
        rows.append(dict(**result,wall=trial["wall"]))
        previous=digest(path)
    return inputs,config,previous,rows


def totals(rows):
    power_count=sum(row["powers"]+row["exceptions"] for row in rows)
    divisors=sorted({d for row in rows for d in row["divisors"]})
    return dict(exponent=p,lower=start,upper=start+len(rows)*step,parts=len(rows),
                powers=power_count,exception_powers=sum(row["exceptions"] for row in rows),
                gmp_checks=sum(row["gmp_checks"] for row in rows),
                wall_seconds=sum(row["wall"] for row in rows),
                loop_seconds=sum(row["times"][0] for row in rows),divisors=divisors)


def advance():
    inputs,config,previous,rows=ledger()
    require(not totals(rows)["divisors"],"recheck the cofactor before extending the interval")
    i=len(rows)
    record=m.trial("band",interval(i),config)
    require(inputs==check_inputs()[0],"inputs changed during run")
    m.save(here/f"slice-{i:02d}.json",dict(previous=previous,sources=inputs,trial=record))
    rows.append(dict(**record["result"],wall=record["wall"]))
    return totals(rows)


if __name__=="__main__":
    require(sys.argv[1:] in ([],["--next"]),"bad argument")
    if sys.argv[1:]:
        print(advance())
    else:
        print(totals(ledger()[3]))
