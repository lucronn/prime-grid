"""Look for unusually well pre-screened, available Mersenne exponents."""
from collections import Counter
import csv
import gzip
from hashlib import sha256
import html
import json
from math import log10, isqrt
from pathlib import Path
import re
import sys
from urllib.request import urlopen

HERE=Path(__file__).resolve().parent
RACE=HERE.parent
DATA=RACE.parents[1]/"prime-candidate-shortcut/20261215"
sys.path.insert(0,str(Path.home()/"Projects/eff-prime-search"))
from rank_public_effort import CURRENT, MINIMUM, GAMMA, pm1_model

BASE="https://www.mersenne.org/"
HIGH=999999999
STEPS=19575
REPORT=BASE+f"report_factoring_effort/?exp_lo={MINIMUM}&exp_hi={HIGH}&bits_lo="
REPORT+="{depth}&bits_hi=95&txt=1&download=1&assigned=-1&ll=-1&prp=-1&pm1={pm1}"

def require(ok,message):
    if not ok:
        raise ValueError(message)

def read(name,url,fetch,sources):
    path=HERE/(name+".gz")
    if fetch and not path.exists():
        with urlopen(url,timeout=15) as f:
            raw=f.read(2000001)
            require(f.status==200 and len(raw)<=2000000,"unexpected response size")
        with path.open("xb") as f:
            f.write(gzip.compress(raw,mtime=0))
    raw=gzip.decompress(path.read_bytes())
    sources[name]=dict(url=url,sha256=sha256(raw).hexdigest())
    return raw.decode()

def get_inputs(fetch,sources):
    result={}
    sets=[]
    for key,tf,pm in (("pm1",1,1),("deep",83,0)):
        text=read(key+".csv",REPORT.format(depth=tf,pm1=pm),fetch,sources)
        unique=set()
        rows=csv.DictReader(text.splitlines())
        for row in rows:
            p=int(row["Exponent"])
            bits=int(row["TF"])
            b1=int(row["P-1 B1"] or 0)
            b2=int(row["P-1 B2"] or b1)
            require(MINIMUM<=p<=HIGH and p%2 and tf<=bits<=95 and
                    ((b2>=b1>=2) or (b1==b2==0 and not pm)) and p not in unique
                    and not row["LL status"] and not row["PRP status"],"unexpected factoring row")
            unique.add(p)
            require(result.setdefault(p,(bits,b1,b2))==(bits,b1,b2),"overlap changed")
        sets.append(unique)
    # A separate list of all unassigned TF83+ rows checks the high
    # end of the P-1 report in both directions.
    require({p for p in sets[1] if result[p][1]}=={p for p in sets[0] if result[p][0]>=83},
            "incompatible queries")
    require(CURRENT in result,"current job needs fresh status")
    return result,dict(pm1=len(sets[0]),deep=len(sets[1]),overlap=len(sets[0]&sets[1]),
                       distinct=len(result),depths=dict(sorted(Counter(str(z[0]) for z in result.values()).items())))

def analyze(fetch):
    sources={}
    data,counts=get_inputs(fetch,sources)
    model=DATA/"pm1prob.c"
    prior=json.loads((DATA/"effort-ranking.json").read_bytes())
    require(sha256(model.read_bytes()).hexdigest()==prior["pm1_source_sha256"],"model changed")
    survive=pm1_model(model)
    def evaluate(p):
        bits,b1,b2=data[p]
        probability=1-survive(p,bits,b1,b2)
        denom=GAMMA*p*(1-probability)/(bits-1)
        return dict(p=p,bits=bits,b1=b1,b2=b2,pm1_rejection=probability,
                    odds_denominator=denom,digits=int(p*log10(2))+1)
    current=evaluate(CURRENT)
    baseline=current["odds_denominator"]*(CURRENT-STEPS)
    rows=[]
    for p in data:
        r=evaluate(p)
        r["relative_to_remaining"]=baseline/(r["odds_denominator"]*(p-STEPS if p==CURRENT else p))
        rows.append(r)
    leaders=sorted(rows,key=lambda r:-r["relative_to_remaining"])
    best=leaders[0]
    # Missing untested TF<=82 exponents with no P-1, charged from seed.
    lower=baseline*81/(GAMMA*MINIMUM*MINIMUM)
    require(lower<best["relative_to_remaining"],"need wider effort query")
    p=best["p"]
    require(all(p%i for i in range(2,isqrt(p)+1)),"exponent not prime")
    assign=json.loads(read("assignments.json",BASE+f"assignments/?exp_lo={p}&exp_hi={p}&f=j",fetch,sources))
    require(assign["parameters"]["exp_lo"]==assign["parameters"]["exp_hi"]==p and
            assign["results_count"]==0 and not assign["results"],"active assignment or query mismatch")
    raw=read("history.html",BASE+f"M{p}",fetch,sources).split("</nav>")[-1]
    text=" ".join(html.unescape(re.sub("<[^>]+>"," ",raw)).split())
    require(f'{p:,}'.replace(","," ") in text and "No known factors, not tested for primality" in text
            and f'No factors below 2 {best["bits"]}' in text
            and f'NF-PM1 B1={best["b1"]}, B2={best["b2"]}' in text,"leader history changed")
    history=[list(map(int,pair)) for pair in re.findall(r"TF: (\d+)-(\d+)",text)]
    covered=set(i for a,b in history for i in range(a,b))
    require(set(range(76,best["bits"]))<=covered,"missing upper bands")
    old=prior["top"][0]["exponent"]
    ranked={r["p"]:i+1 for i,r in enumerate(leaders)}
    # Use the historical model mismatch only as a sensitivity parameter.
    sample=json.loads((DATA/"deep-screen.json").read_bytes())
    scale=sample["observed_fraction"]/sample["modeled_fraction"]
    def scaled(r):
        return GAMMA*r["p"]*(1-r["pm1_rejection"]*scale)/(r["bits"]-1)
    revised=scaled(current)*(CURRENT-STEPS)/(scaled(best)*p)
    return dict(sources=sources,as_of=assign["timestamp"],reports=counts,leaders=leaders[:4],
                excluded_unmodeled_upper=lower,previous_top=old,previous_rank=ranked.get(old),
                current=current,current_rank=ranked[CURRENT],prior_steps=STEPS,
                high_tf_intervals=history,pm1_sensitivity=scale,relative_at_reduced_pm1=revised,
                top_bpw=p/(9*2**20))

if __name__=="__main__":
    record=sys.argv[1:]==["--record"]
    report=analyze(record)
    if record:
        with (HERE/"ranking.json").open("x") as f:
            json.dump(report,f,indent=2)
    require(json.loads((HERE/"ranking.json").read_bytes())==report,"replay differs")
    print(report["reports"],report["as_of"])
    print(*report["leaders"][:2],sep="\n")
    print("prior leader",report["previous_rank"],"sensitivity",report["relative_at_reduced_pm1"])
