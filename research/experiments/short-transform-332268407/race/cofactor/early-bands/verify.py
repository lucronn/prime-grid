"""Offline verification for the two early PrimeNet factor intervals."""
from hashlib import sha256
from math import gcd, isclose
import json
import sys

from assemble import bundle, controller, here, positive, recorded, require, targets

def counts(p,start,stop):
    # Sum per residue of k modulo 4*3*5*7*11, without constructing GPU jobs.
    positions = blocks = 0
    for r in range(4620):
        q = 2*p*r+1
        if q%8 not in (1,7) or gcd(q,1155)!=1:
            continue
        n = (stop-1-r)//4620 - (start-1-r)//4620
        positions += n
        blocks += (n+8191)//8192
    return positions, blocks

def parse(line,tag,p):
    label,*body = line.split()
    require(label==tag,"expected "+tag+", got "+line)
    if tag=="done":
        index=int(body.pop(0))
    fields={}
    matches=[]
    for pair in body:
        name,value=pair.split("=")
        if name=="k":
            k=int(value)
            require(pow(2,p,2*p*k+1)==1,"invalid match")
            matches.append(k)
        else:
            fields[name]=float(value) if name=="seconds" else int(value)
    if tag=="done":
        fields["index"]=index
    if "hits" in fields:
        require(len(matches)==fields["hits"] and 0<fields["powers"]<=fields["positions"],
                "invalid sieve counts")
        fields["matches"]=matches
    require(fields.get("p",p)==p and fields.get("seconds",1)>0,"wrong target or elapsed time")
    return fields

def audit():
    saved = recorded()
    raw=(here/"result.json").read_bytes()
    log=json.loads(raw)
    bill=json.loads((here/"budget.json").read_bytes())
    lease,=bill["history"]
    report=log["report"]
    require(not bill["active"] and controller.transport.idle(lease["release_meter"])
            and 0<lease["peak_rate"]<=controller.ceiling,"release or rate mismatch")
    require(controller.hashes(bundle())==log["sources"]==lease["sources"]==report["sources"]==
            json.loads((here/"checked.json").read_bytes())["sources"],"source hashes differ")
    require(report["digest"]==sha256(log["text"].encode()).hexdigest(),"transfer hash mismatch")
    rows=iter(log["text"].splitlines())
    samples=0
    for p,k in positive:
        test=parse(next(rows),"known",p)
        require(test["blocks"]==7 and test["matches"]==[k]*7,"lost control")
        samples+=test["powers"]

    trials=[]
    chosen=[]
    bands=[]
    for p,stop_bit in targets.items():
        choices={}
        for low in (True,False):
            start=((1<<(63 if low else 66))-2)//(2*p)+1
            expected=counts(p,start,start+2_000_000_000)
            rates=[]
            for limit in (4096,16384,32768):
                modes=[0,2+int(p==339589931)]
                if low:
                    modes += [1,4+int(p==339589931)]
                observed=set()
                timing={mode:0 for mode in modes}
                for rep in range(3):
                    if rep==2:
                        modes.reverse()
                    for mode in modes:
                        if rep==0:
                            test=parse(next(rows),"sample",p)
                            require(test["blocks"]==8 and test["mode"]==mode,"sample configuration")
                            samples+=test["powers"]
                        runs=parse(next(rows),"bench",p)
                        require((runs["positions"],runs["blocks"])==expected and runs["mode"]==mode,
                                "benchmark size or variant")
                        observed.add((runs["powers"],tuple(runs["matches"])))
                        if rep:
                            timing[mode]+=runs["seconds"]
                require(len(observed)==1,"inconsistent arithmetic variants")
                for mode in modes:
                    item=parse(next(rows),"rate",p)
                    require((item["mode"],item["limit"],item["low"])==(mode,limit,low)
                            and isclose(item["seconds"],timing[mode],rel_tol=1e-8),"bad times")
                    rates.append(item)
                    trials.append(item)
            best=min((r for r in rates if not low or r["mode"] in (1,4,5)),
                     key=lambda r:r["seconds"])
            choices[low]=best
            baseline=min(r["seconds"] for r in rates if r["mode"]==0)
            chosen.append(dict(**best,fastest_generic_seconds=baseline,ratio=baseline/best["seconds"]))

        found=[]
        for bit in range(64,stop_bit+1):
            choice=choices[bit==64]
            first=pos=1 if bit==64 else ((1<<(bit-1))-2)//(2*p)+1
            stop=((1<<bit)-2)//(2*p)+1
            positions=powers=blocks=0
            elapsed=0
            hits=[]
            while pos<stop:
                test=parse(next(rows),"sample",p)
                require(test["blocks"]==8 and test["mode"]==choice["mode"],"bad sample")
                samples+=test["powers"]
                interval=parse(next(rows),"range",p)
                end=min(pos+20_000_000_000,stop)
                require(interval==dict(first=pos,stop=end),"gap or overlap")
                result=parse(next(rows),"band",p)
                require((result["positions"],result["blocks"])==counts(p,pos,end) and
                        result["mode"]==choice["mode"],"wrong wheel coverage")
                require(all(pos<=k<end for k in result["matches"]),"bad divisor index")
                positions+=result["positions"]
                powers+=result["powers"]
                blocks+=result["blocks"]
                elapsed+=result["seconds"]
                hits+=result["matches"]
                pos=end
            done=parse(next(rows),"done",p)
            require(done["index"]==len(bands) and done["bits"]==bit and done["seconds"]>=elapsed,
                    "wrong band completion")
            found+=hits
            bands.append(dict(p=p,bits=bit,first=first,stop=stop,positions=positions,powers=powers,
                blocks=blocks,wall=done["seconds"],sieve_seconds=elapsed,
                divisors=[2*p*k+1 for k in hits],new=[2*p*k+1 for k in hits if k not in saved[p]]))
        require(all(found.count(k)==1 for k in saved[p]),"published factor missing")

    require(next(rows,None) is None and len(bands)==9,"unexpected termination")
    totals={key:sum(row[key] for row in bands) for key in ("positions","powers","wall","sieve_seconds")}
    return dict(result_sha256=sha256(raw).hexdigest(),estimated_units=bill["elapsed_estimate"],
                controls=len(positive),host_samples=samples,chosen=chosen,totals=totals,
                bands=bands,trials=trials)

if __name__=="__main__":
    result=audit()
    if sys.argv[1:]==["--record"]:
        with (here/"audit.json").open("x") as f:
            json.dump(result,f,indent=2)
    require(result==json.loads((here/"audit.json").read_bytes()),"replay differs")
    print({k:v for k,v in result.items() if k not in ("trials","bands")})
    print([q for b in result["bands"] for q in b["new"]])
