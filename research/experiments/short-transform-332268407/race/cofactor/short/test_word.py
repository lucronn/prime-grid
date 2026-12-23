"""Exercise the archive screen from a low-word read only. All GPU calls are guarded."""
from decimal import Decimal, localcontext
import json
import os
from pathlib import Path
import sys
import tempfile

from words import archive, here, possible, require, WORD

race=archive.parent
src=race/"checked-prpll"
sys.path.insert(0,str(race/"phi6/union64"))
import shared
from sieve import guarded, digest

prp=1_000_000_007
small=332_193_887
old=archive/f"{small}-1.log"
spec="1:1K:14:1K:101"
other="1:1K:16:1K:101"
small_spec="1:512:9:1K:101"
objects=sorted(p for p in (src/"build-metal").glob("*.o") if p.name!="main.o")
log=here/"gpu.json"


def fingerprints():
    require((src/"revision").read_text()=="1f58cbc624bc8659f01ee556398bf164f32a500d" and
            len(objects)>30,"incomplete pinned Metal build")
    paths=[Path(__file__),here/"low.cpp",here/"words.py",here/"words.json",old,
           src/"revision",src/"src/Gpu.h",src/"src/state.h",*objects]
    return {path.name:digest(path) for path in paths}


def build(lock,out):
    folder=src/"src"
    args=["clang++","-O3","-flto","-DNDEBUG","-std=c++20","-DMETAL_BACKEND",
          "-I"+str(folder),"-I"+str(folder/"metal"),"-isystem","/opt/homebrew/include",
          here/"low.cpp",*objects,"-L/opt/homebrew/lib","-lgmpxx","-lgmp",
          "-framework","Foundation","-framework","Metal","-o","low"]
    guarded(args,out,lock)
    return digest(out/"low")


def run(lock,out,case):
    p,e,prefix,fft,verify,fold=case
    raw,wall=guarded(["./low",str(p),str(e),str(prefix),fft,str(verify),str(fold)],out,lock)
    return dict(case=list(case),wall=wall,lines=raw.splitlines())


def parse(record):
    p,e,prefix,fft,verify,fold=record["case"]
    line,=[s for s in record["lines"] if s.startswith("LOW ")]
    _,exponent,count,width,low,ok,reduced,chain,partial,read,seconds=line.split()
    require((int(exponent),int(count),int(width))==(p,e.bit_length()-prefix,prefix),"wrong length")
    require(ok=="1" and len(low)==16 and float(partial)>0 and (float(read)>0)==bool(verify),
            "word unresolved or comparison missing")
    require(record["wall"]>=float(seconds)>float(chain)>0,"bad timer")
    require(any(fft in s for s in record["lines"]),"different FFT")
    return dict(low=low,folded=reduced,squares=int(count),power=float(chain),
                read_word=float(partial),read_all=float(read),driver=float(seconds))


def first_wrap(p):
    with localcontext() as ctx:
        ctx.prec=80
        bits=Decimal(3).ln()/Decimal(2).ln()
        h=int(Decimal(p)/bits)+1
        ratio=Decimal(2)**(h*bits-p)
        q=int(ratio)
        require(0<h*bits-p<bits and q in (1,2) and Decimal("1e-48")<ratio-q<1-Decimal("1e-48"),
                "ambiguous reduction")
        # floor(3^h / (2^p-1)) = q; the denominator correction < 2^-p * 6.
        return h,q,f"{(pow(3,h,WORD)+q)%WORD:016X}"


def controls():
    known,=[s.split() for s in old.read_text().splitlines() if s.startswith("CHECK ")]
    _,p,f,e,low,_,check,_=known
    p,f,e=int(p),int(f),int(e)
    require(p==small and pow(2,p,f)==1 and e==f-1 and int(check)==pow(3,e,f),"invalid archive")
    rows=json.loads((here/"words.json").read_bytes())["rows"]
    require(any(t["p"]==p and t["kind"]==1 and t["log"]==digest(old) for t in rows),"no record")
    h,_,_=first_wrap(prp)
    # The longer exponent is a reduced arithmetic control, not a claimed divisor.
    dense=(h<<41)+12345678901
    return [
        ("known", [small,e,22,small_spec,1,0],low.upper()),
        ("wrap", [prp,h,22,spec,1,0],first_wrap(prp)[2]),
        ("multiple", [3*small,e,22,spec,1,small],low.upper()),
        ("wide", [prp,dense,22,spec,1,0],None),
        ("repeat", [prp,dense,4,other,0,0],None)
    ]


def decode(row,control):
    name,case,word=control
    require(row["case"]==case,"wrong inputs")
    result=parse(row)
    if word:
        require(result["folded" if name=="multiple" else "low"]==word,"wrong external word")
    return result


def audit(data):
    require(data["inputs"]==fingerprints(),"inputs changed")
    runs={c[0]:decode(data["runs"][c[0]],c) for c in controls()}
    require(runs["wide"]["low"]==runs["repeat"]["low"],"different challenge results")
    return dict(first_reduction=list(first_wrap(prp)[:2]),results=runs)


def save(path,value):
    with tempfile.NamedTemporaryFile(dir=here,mode="w",delete=False) as f:
        json.dump(value,f,indent=2)
        f.write("\n")
    tmp=Path(f.name)
    try:
        os.link(tmp,path)
    finally:
        tmp.unlink()


def measure():
    require(not log.exists(),"controls complete")
    data=dict(inputs=fingerprints(),runs={})
    with shared.device() as (lock,out):
        binary=None
        for control in controls():
            name,case,_=control
            dest=here/f"gpu-{name}.json"
            if dest.exists():
                sample=json.loads(dest.read_bytes())
                require(sample["inputs"]==data["inputs"],"stale control")
                row=sample["row"]
            else:
                if not binary:
                    binary=build(lock,out)
                row=run(lock,out,case)
                row["binary"]=binary
                print(name,decode(row,control),flush=True)
                save(dest,dict(inputs=data["inputs"],row=row))
            data["runs"][name]=row
    data["summary"]=audit(data)
    save(log,data)


def screen(f):
    # Verify divisibility directly. possible() also checks the base-3
    # period, so the word comparison does not rely on f being prime.
    require(1<<70<=f<1<<72 and (f-1)%(2*prp)==0 and pow(2,prp,f)==1,"invalid factor")
    recorded=json.loads(log.read_bytes())
    require(audit(recorded)==recorded["summary"],"control mismatch")
    with shared.device() as (lock,out):
        binary=build(lock,out)
        rows=[run(lock,out,[prp,f-1,width,fft,0,0]) for width,fft in ((22,spec),(4,other))]
    low,check=[parse(row)["low"] for row in rows]
    require(low==check,"inconsistent low word")
    words=sorted(f"{a:016X}" for a in possible(prp,[f],1,int(low,16)))
    result=dict(factor=f,words=words,possible="7F7891AA9317B6E5" in words)
    save(here/f"screen-{f}.json",dict(result=result,runs=rows,binary=binary,control=digest(log)))
    print(result)


if __name__=="__main__":
    if sys.argv[1:]==["--measure"]:
        measure()
    elif len(sys.argv)==3 and sys.argv[1]=="--screen":
        screen(int(sys.argv[2]))
    else:
        require(len(sys.argv)==1,"bad option")
        data=json.loads(log.read_bytes())
        require(audit(data)==data["summary"],"GPU results changed")
        print(data["summary"])
