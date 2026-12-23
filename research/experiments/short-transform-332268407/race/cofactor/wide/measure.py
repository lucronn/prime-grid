"""Compare wide Montgomery arithmetic and shared marking, reusing the 70-bit sieve."""
from functools import lru_cache
import json
from math import isqrt
import os
from pathlib import Path
import re
from statistics import median
import sys
import tempfile

here=Path(__file__).resolve().parent
prev=here.parent/"b70"
sys.path[:0]=[str(prev),str(here.parents[1]/"phi6/union64")]
import controls
import shared
from sieve import project, guarded, digest, require

p=controls.P
stride=2*p
old=json.loads((prev/"band.json").read_bytes())
methods=("six","three")
names=("six.cl","three.cl","paired.h","paired.cl","wide.cpp","measure.py")
benchmark=here/"timing.json"
first=controls.interval(1<<70,1<<71)[0]
# Use the same arithmetic for all methods. A larger prime table strikes
# additional composites in r and q before exponentiation.
window=(first,first+5_499_999_999)
cases=[(335073749,1,1803042740599),(335075617,33,84666551191),(335092301,43,52466860801),
       (335067157,8,607782859141),(335078581,60,68604371317),(335065849,57,236002630867),
       (335099041,83,1293750685273),(335098609,105,1856994966283)]


def sources():
    files=[project/"pm1_complement.cpp",project/"pm1_complement.cl",prev/"band.cpp",
           prev/"controls.py",here.parent/"effort-1000000007.json"]
    for path in files:
        require(digest(path)==old["hashes"][path.name],"changed reference "+path.name)
    files += [prev/"band.json",Path(shared.__file__),Path(shared.sieve.__file__)]
    files.extend(here/n for n in names)
    return {path.name:digest(path) for path in files}


def change(src,left,right):
    require(src.count(left)==1,"expected one occurrence of "+left)
    return src.replace(left,right)


def build(lock,out,method,limit,joint):
    require(method in methods and limit in (4096,8192,16384,32768),"unsupported settings")
    host=(project/"pm1_complement.cpp").read_text().split("int main(")[0]
    host=change(host,"sieve_limit=4096",f"sieve_limit={limit}")
    prior=(prev/"band.cpp").read_text()
    extra=prior[prior.index("using Residue="):prior.index("int main(")]
    extra=change(extra,"void exceptions(Gpu& gpu)","void exceptions(Gpu& gpu, W first, W last)")
    extra=change(extra,"composite(800001)","composite(1600001)")
    extra=change(extra,"static_assert(last < 800000ULL*800000);",
                 'require(last < 1600000ULL*1600000 && last < b1*b1,"range");')
    base=(project/"pm1_complement.cl").read_text()
    start=base[base.index("#define WIDTH"):base.index("// R=2^70")]
    tail=base[base.index("// Reciprocal ="):]
    if joint:
        host=host[:host.index("std::vector<Strike> strikes(")]+(here/"paired.h").read_text()+host[host.index("bool admissible("):]
        left=tail.index("    for (uint i=lane; i<nstrikes;")
        tail=tail[:left]+(here/"paired.cl").read_text()+tail[tail.index("    barrier(",left):]
    text=host+"\nconstexpr W b1=11000000;\n"+extra
    shader=start+(here/(method+".cl")).read_text()+"\n"+tail
    header=out/"shared.h"
    header.write_text(text)
    (out/"wide.cl").write_text(shader)
    guarded(["clang++","-O3","-std=c++20","-I.","-isystem","/opt/homebrew/include",here/"wide.cpp",
             "-L/opt/homebrew/lib","-lgmpxx","-lgmp","-framework","OpenCL","-o","wide"],out,lock)
    return dict(executable=digest(out/"wide"),header=digest(header),kernel=digest(out/"wide.cl"))


@lru_cache(maxsize=16)
def exceptions(lo,hi):
    count=total=0
    for r in controls.primes_through(isqrt(hi)):
        power=r*r
        while power<=controls.B1:
            power*=r
        n,t=controls.multiples(power,lo,hi)
        count+=n
        total+=t
    require(hi<controls.B1**2 and total<1<<64,"unsupported exception range")
    return count,total


@lru_cache(maxsize=16)
def schedule(lo,hi):
    return controls.paired(lo,hi)


def parse(lines,mode,lo,hi):
    require(mode in ("time", "sample", "band"), "unknown transcript format")
    raw=iter(lines)
    def read(name):
        line=next(raw)
        require(line.startswith(name+" "),"missing "+name)
        return dict(re.findall(r"(\w+)=(\S+)",line)),[int(k) for k in re.findall(r" k=(\d+)",line)]
    def powers(name,exponent):
        a,hits=read(name)
        require(int(a["p"])==exponent and int(a["paired"])==1 and int(a["hits"])==len(hits) and
                0<int(a["powers"])<=int(a["positions"]) and float(a["seconds"])>0,"bad power counts")
        require(all(pow(2,exponent,2*exponent*k+1)==1 for k in hits),"failed divisor")
        return a,hits

    checked=0
    found=set()
    count=0
    if mode=="band":
        for exponent,m,r in cases:
            a,hits=powers("known",exponent)
            require(hits==[m*r]*7 and int(a["blocks"])==7,"control failed")
            checked+=int(a["powers"])
        other=[]
        for line in raw:
            if line.startswith("factor k="):
                other.append(int(line.split("=")[1]))
                continue
            require(line.startswith("exceptions "),"missing exceptions")
            a=dict(re.findall(r"(\w+)=(\S+)",line))
            break
        count=int(a["count"])
        require((count,int(a["sum"]))==exceptions(lo,hi) and int(a["hits"])==len(other)
                and int(a["checked"])>=count//997,"incorrect exceptions")
        checked+=int(a["checked"])
        found.update(other)
    require(next(raw)==f"interval first={lo} last={hi}","wrong boundaries")
    sample,hits=powers("sample",p)
    require(int(sample["blocks"])==8,"bad sample size")
    checked+=int(sample["powers"])
    plan=schedule(lo,hi)
    trial=[]
    for _ in range(3 if mode=="time" else 1):
        a,matched=powers("paired",p)
        require(all(int(a[key])==plan[key] for key in ("blocks","positions")) and
                set(hits)<=set(matched),"bad schedule or sample")
        trial.append((int(a["powers"]),sorted(matched),float(a["seconds"])))
    require(all(row[:2]==trial[0][:2] for row in trial) and next(raw,None) is None,"different repeats")
    found.update(trial[0][1])
    require(all(lo<=k<=hi and pow(2,p,stride*k+1)==1 for k in found),"bad divisor or position")
    return dict(first=lo,last=hi,powers=trial[0][0],exceptions=count,gmp_checks=checked,
                times=[row[2] for row in trial],divisors=[stride*k+1 for k in sorted(found)],**plan)


def trial(mode,interval,config):
    lo,hi=interval
    with shared.device() as (lock,out):
        build_hashes=build(lock,out,**config)
        raw,wall=guarded(["./wide","wide.cl",str(lo),str(hi),mode],out,lock)
    lines=raw.splitlines()
    result=parse(lines,mode,lo,hi)
    print(config,mode,result["powers"],result["times"],result["divisors"],round(wall,3),flush=True)
    return dict(config=config,mode=mode,hashes=build_hashes,lines=lines,result=result,wall=wall)


def save(path,obj):
    with tempfile.NamedTemporaryFile(dir=here,delete=False) as f:
        f.write((json.dumps(obj,indent=2)+"\n").encode())
    temp=Path(f.name)
    try:
        os.link(temp,path)
    finally:
        temp.unlink()


def verify(data):
    require(data["sources"]==sources(),"inputs changed")
    by_method={}
    same={}
    grouped={}
    for index,row in enumerate(data["trials"]):
        config=row["config"]
        require(config==next_method(data["trials"][:index]),"timing order changed")
        result=parse(row["lines"],"time",*window)
        require(result==row["result"] and row["wall"]>=sum(result["times"]),"timing mismatch")
        key=(config["method"],config["limit"],config["joint"])
        signature=result["powers"],result["divisors"]
        require(same.setdefault(config["limit"],signature)==signature,"method disagreement")
        grouped.setdefault(key,[]).extend(result["times"])
    require(len(data["trials"])==12 and all(len(v)==6 for v in grouped.values()) and len(grouped)==6,
            "missing timing")
    require(len({tuple(v[1]) for v in same.values()})==1,"divisor disagreement")
    for key,times in grouped.items():
        by_method[key]=median(times)
    best=min(grouped,key=by_method.get)
    return dict(winner=dict(method=best[0],limit=best[1],joint=best[2]),
                medians={str(key):v for key,v in by_method.items()},
                speedup=by_method["six",4096,False]/by_method[best])


def next_method(trials):
    n=len(trials)
    if n<2 or n>=10:
        return dict(method=methods[n if n<2 else 11-n],limit=4096,joint=False)
    winner=min(trials[:2],key=lambda t:median(t["result"]["times"]))
    limits=(4096,8192,16384,32768,32768,16384,8192,4096)
    return dict(method=winner["config"]["method"],limit=limits[n-2],joint=True)


def compare():
    require(not benchmark.exists(),"benchmark already recorded")
    data=dict(sources=sources(),trials=[])
    for index in range(12):
        config=next_method(data["trials"])
        path=here/f"sample-{index:02d}.json"
        if path.exists():
            sample=json.loads(path.read_bytes())
            require(sample["sources"]==data["sources"] and sample["trial"]["config"]==config,
                    "saved inputs differ")
            record=sample["trial"]
            require(parse(record["lines"],"time",*window)==record["result"],"invalid saved sample")
        else:
            record=trial("time",window,config)
            require(data["sources"]==sources(),"benchmark inputs changed")
            save(path,dict(sources=data["sources"],trial=record))
        data["trials"].append(record)
    data["summary"]=verify(data)
    save(benchmark,data)
    print(data["summary"])


if __name__=="__main__":
    if sys.argv[1:]==["--compare"]:
        compare()
    elif sys.argv[1:]==["--check"]:
        for method in methods:
            trial("control",window,dict(method=method,limit=4096,joint=True))
    else:
        require(len(sys.argv)==1,"bad arguments")
        data=json.loads(benchmark.read_bytes())
        require(verify(data)==data["summary"],"benchmark mismatch")
        print(data["summary"])
