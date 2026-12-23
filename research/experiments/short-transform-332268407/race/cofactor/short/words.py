"""Eliminate the large quotient and division from the archived cofactor screen.

Write M=fC. The archive gives only A mod W, W=2^64, for 0<=A<M.
For a prime C we need A = sign*S mod C for the short residue 0<=S<M.
The possible integers j=(A-sign*S)/C lie in (-f,f) for sign=+1,
[0,2f) for sign=-1. Small arithmetic supplies j mod f, leaving at most
two lifts and requiring just the low word of S. A match is inconclusive.
"""
from hashlib import sha256
import json
from math import gcd, lcm, prod
from pathlib import Path
import sys

here=Path(__file__).resolve().parent
archive=here.parent
project=Path.home()/"Projects/eff-prime-search"
sys.path.insert(0,str(project))
import cofactor_screen as full
from cofactor_screen import require, traces, WORD


def possible(p, factors, kind, low):
    f=prod(factors)
    require(1<f and kind in (0,1,4) and 0<=low<WORD and p>3 and p%2,"invalid inputs")
    cm,rem=divmod((pow(2,p,f*f)-1)%(f*f),f)
    require(not rem and gcd(cm,f)==1,"invalid divisor")
    cw=(pow(2,p,WORD)-1)*pow(f,-1,WORD)%WORD
    if kind==0:
        require(f%24==7,"radical required")
        period=lcm(*(q-1 if q%12 in (1,11) else q+1 for q in factors))
        require(traces(period,f)==(2,4),"unverified period")
        z=traces(pow(2,p-2,period),f)[0]
        short=traces((f+1)//4,f)[0]
        signs=(1,-1)
    else:
        period=lcm(*(q-1 for q in factors))
        require(pow(3,period,f)==1,"unverified period")
        if kind==1:
            z=pow(3,(pow(2,p,period)-2)%period,f)
            short=pow(3,f-1,f)
            signs=(1,)
        else:
            z=pow(3,pow(2,p-1,period),f)
            short=pow(3,(f+1)//2,f)
            c12=(pow(2,p,12)-1)*pow(f,-1,12)%12
            signs=(1 if c12 in (1,11) else -1,)
    answers=set()
    for sign in signs:
        correction=(z-sign*short)*pow(cm,-1,f)%f
        for j in (correction,correction-sign*f):
            if j==-f:
                continue
            answers.add((sign*low+j*cw)%WORD)
    return answers


def controls():
    groups=[(11,[23]),(11,[89]),(23,[47]),(29,[233,1103]),(37,[223]),
            (41,[13367]),(67,[193707721]),(47,[2351,13264529]),
            (53,[69431,20394401]),(109,[745988807])]
    counts={str(k):0 for k in (0,1,4)}
    for p,factors in groups:
        m=(1<<p)-1
        f=prod(factors)
        for kind,exponent,short in ((1,m-1,f-1),(4,(m+1)//2,(f+1)//2)):
            a=pow(3,exponent,m)
            s=pow(3,short,m)
            require(a%WORD in possible(p,factors,kind,s%WORD),"missed PRP control")
            counts[str(kind)]+=1
        if f%24==7:
            a=4
            for _ in range(p-2):
                a=(a*a-2)%m
            word=traces((f+1)//4,m)[0]%WORD
            require(a%WORD in possible(p,factors,0,word),"missed LL control")
            counts["0"]+=1
    return counts


def verified_rows():
    summary=json.loads((archive/"summary.json").read_bytes())
    require(summary==full.screen(archive),"archived data changed")
    for row in summary["results"]:
        for test in row["tests"]:
            yield row["p"],row["factors"],test["kind"],[test["predicted"]],test["published"]
    for row in summary["lucas_lehmer"]["results"]:
        yield row["p"],row["factors"],0,row["predicted"],[row["published"]]


def evaluate():
    result=[]
    for p,factors,kind,prior,observed in verified_rows():
        f=prod(factors)
        e={0:(f+1)//4,1:f-1,4:(f+1)//2}[kind]
        word,_,_,log=full.power_summary(archive,p,f,e,kind,False)
        tests=sorted(f"{x:016X}" for x in possible(p,factors,kind,word))
        require(set(prior)<=set(tests),"missed full prediction")
        result.append(dict(p=p,kind=kind,low=f"{word:016X}",candidates=tests,
                           matches=sorted(set(observed)&set(tests)),log=log))
    paths=[archive/"summary.json",Path(full.__file__),Path(__file__)]
    return dict(inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in paths},
                controls=controls(),unique=len({r["p"] for r in result}),tests=len(result),
                matches=[r["p"] for r in result if r["matches"]],rows=result)


if __name__=="__main__":
    require(sys.argv[1:] in ([],["--record"]),"invalid option")
    report=evaluate()
    path=here/"words.json"
    if sys.argv[1:]:
        with path.open("x") as out:
            json.dump(report,out,indent=2)
            out.write("\n")
    require(report==json.loads(path.read_bytes()),"changed summary")
    print({k:v for k,v in report.items() if k not in ("rows","inputs")})
