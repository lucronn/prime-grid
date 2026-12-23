"""Recheck the bounds, divisors, matched GPU results and optional full-width replay."""
import fcntl
import json
from math import gcd
import re
import sys

import criterion
import sieve
import validate
from criterion import require
from sieve import here, digest, idle_search


def read(name):
    return json.loads((here/name).read_bytes())


def verify_screens():
    candidates = criterion.family()
    rows = [r for r in candidates if r["m"] not in (258280326,268435456)]
    known = 77309411329
    require(criterion.factor_test(268435456,known),"incorrect historical factor")
    previous = None
    ops = samples = 0
    seconds = 0
    rejected = []
    cancelled = []
    for low,high in zip(sieve.tiers,(48,56,60,62)):
        name=f"through{high}.json"
        data=read(name)
        require(data["previous_sha256"]==previous and data["sha256"]==sieve.metadata(),
                "broken source or interval chain")
        require(data["lower_bits"]==low and data["upper_bits"]==high,"bad limits")
        require(data["small"]==criterion.controls() and data["algebraic"]==criterion.algebraic_split(),
                "bad arithmetic controls")
        checks,results=sieve.analyze("\n".join(data["raw"]),rows,low,high)
        require(results==data["trials"] and checks==data["known_controls"],"bad recorded trials")
        count=sum(x["band"]["powers"] for x in results)
        gmp=sum(r["powers"] for r in checks)+sum(x["sample"]["powers"] for x in results)
        require(count==data["powers"] and gmp==data["gmp_checks"],"incorrect counts")
        ops+=count
        samples+=gmp
        seconds+=data["wall_seconds"]
        for r in results:
            m=r["m"]
            for k in r["band"]["multipliers"]:
                q=6*m*k+1
                x=pow(2,m,q)
                # Different verification: gcd with the full numerator and
                # the denominator using only remainders at small q.
                require(pow(2,3*m,q)==q-1 and gcd(q,3)==1,"bad parent divisor")
                d=gcd(q,x+1)
                if d>1:
                    cancelled.append(dict(m=m,divisor=d))
                if d!=q:
                    require(q//d in r["factors"],"missing divisor of candidate")
            for q in r["factors"]:
                x=pow(2,m,q)
                require(1<q<1<<high and (pow(4,m,q)-x+1)%q==0,"bad candidate divisor")
                rejected.append(dict(m=m,divisor=q,two_power_m_mod_divisor=x))
        rows=[row for row,trial in zip(rows,results,strict=True) if not trial["factors"]]
        require([r["m"] for r in rows]==data["survivors"],"wrong survivors")
        previous=digest(here/name)
    require(len(rows)+len({x["m"] for x in rejected})+2==len(candidates),"incomplete partition")
    return dict(original=len(candidates),published=dict(m=268435456,divisor=known),
                algebraic=criterion.algebraic_split(),local_factors=rejected,cancelled=cancelled,
                survivors=rows,wall_seconds=seconds,powers=ops,gmp_checks=samples,
                through_bits=62,terminal_sha256=previous)


def prefix():
    chain=read("chain.json")
    require(all(digest(here/k)==v for k,v in chain["sha256"].items()),"prefix source changed")
    parsed=validate.decode("\n".join(chain["raw"]))
    require(all(chain[k]==v for k,v in parsed.items()) and chain["bounds"]==validate.bounds(),
            "prefix verification failed")
    require(chain["candidate"]==criterion.family()[0],"wrong exponent")
    return parsed


def dense():
    files=["dense","dense.mm","chain.json","audit.py"]
    hashes={name:digest(here/name) for name in files}
    path=here/"dense.json"
    if sys.argv[1:]==["--dense"]:
        with (idle_search.production/"worker.lock").open("a+") as lock:
            fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
            raw,elapsed=sieve.guarded([here/"dense"],here,lock)
        print(raw,flush=True)
    else:
        require(len(sys.argv)==1,"expected --dense or no options")
        old=read(path)
        raw="\n".join(old["raw"])
        elapsed=old["wall_seconds"]
    lines=raw.splitlines()
    require(lines[0]=="DEVICE Apple M4" and lines[2]=="PASS extremal coefficients" and
            lines[-2:]==["PASS range fault 1","PASS range fault -1"],"incomplete controls")
    checked=re.findall(r"^PASS GMP (\d+) (\d+) ([0-9a-f]{64})$",raw,re.M)
    require([i for i,n,h in checked]==["1","9"] and all(42000000<int(n)<=42467328 for i,n,h in checked),
            "wrong rational control")
    times=re.findall(r"^STEPS (\d+) (\d+) ([0-9.]+) ([0-9.]+) 0$",raw,re.M)
    require([(i,n) for i,n,g,w in times]==[("0","1"),("1","8")],"wrong step groups")
    ms=float(times[1][3])
    require(0<float(times[1][2])<=ms+0.02 and ms<1000,"invalid GPU timing")
    result=dict(raw=lines,wall_seconds=elapsed,sha256=hashes,ms_per_square=ms,
                projected_days=ms*(2*validate.m-1)/86400000)
    if sys.argv[1:]:
        path.write_text(json.dumps(result,indent=2)+"\n")
    else:
        require(result==old,"dense receipt changed")
    return result


if __name__=="__main__":
    report=verify_screens()
    report["prefix"]=prefix()
    report["dense"]=dense()
    path=here/"audit.json"
    if sys.argv[1:]:
        path.write_text(json.dumps(report,indent=2)+"\n")
    else:
        require(report==read(path),"audit differs")
    print(len(report["survivors"]),"survivors",report["powers"],"powers",report["gmp_checks"],
          "GMP spot checks",report["dense"]["ms_per_square"],"ms",report["dense"]["projected_days"],"days")
