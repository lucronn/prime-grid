"""Wider shared trial factoring. One invocation runs a single short, guarded interval."""
import json
from math import gcd
from pathlib import Path
import sys

here = Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/"union64"))
import shared as s
import experiment
from shared import require, replace_one, digest, guarded
from criterion import factor_test

signed = here.parents[1]/"cofactor/b70/signed.cl"
limits = {"signed":70,"wide":88}
start = 1<<64
span = 1<<63
sample = 1<<59


def sources():
    paths = [here/"wide.cl",here/"scan.py",here/"check.py",signed,
             s.here/"experiment.py",s.here/"results.json"]
    return dict(**s.sources(), **{str(f.relative_to(here.parents[1])):digest(f) for f in paths})


def candidates():
    rows = s.candidates()
    data = json.loads((s.here/"results.json").read_bytes())
    require(experiment.verify(rows,data)==data["summary"],"64-bit audit changed")
    require(sorted(r["m"] for r in rows)==data["summary"]["survivors"],"missing 64-bit row")
    return rows


def controls(mode):
    # q just above 2^64, a 70-bit divisor transferred between exponents,
    # and a composite within 2^36 of 2^72, among other cases.
    tests = [(74056928,0,105131755012,-1,True),
             (31352624,0,3174374135252,-1,True),
             (62705248,0,1587187067626,1,False),
             (31352624,23,3174374135252,1,True)]
    if mode=="wide":
        tests += [(71059872,0,3665889663086,-1,True),
                  (336676480,0,1627881401828,-1,False),
                  (336892160,0,1626839224234,1,False),
                  (314673804,0,2347317485604,1,False),
                  (168121044,0,4681514352640,-1,True),
                  (168121044,23,4681514352640,1,True),
                  (336242088,0,2340757176320,1,False)]
    for m,gap,k,sign,actual in tests:
        q = 6*m*k+1
        require(start<q<1<<limits[mode] and pow(2,s.exponent(m,gap,k),q)==sign%q,
                "invalid control")
        require(factor_test(m,q)==actual,"wrong control classification")
    return [(m,gap,0,k,k) for m,gap,k,sign,actual in tests]


def jobs(rows,lo,hi):
    # Ownership depends on the exponents alone. Reuse the audited
    # exclusion classes with new exact inclusive multiplier bounds.
    template = s.plan(rows,"shared",s.lower,s.upper)
    return [(m,gap,omit,(lo-2)//(6*m)+1,(hi-2)//(6*m))
            for m,gap,omit,_,_ in template]


def old_reduction():
    source = signed.read_text().split("__kernel void prime_powers")[0]
    source = replace_one(source,"    uint recoded = p+71;", """    uint low=(uint)k&31;
    uint gap=(uint)initial;
    if (low) gap=min(gap,30u-clz(low & (0u-low)));
    ulong recoded=((ulong)p<<gap)+71;
    bits=58-clz(recoded);""")
    return "#define MASK 16383u\n"+source


def build(mode,lock,out):
    host,kernel = s.specialize("shared")
    # Prevent high * (2^32 mod s) overflowing in the wheel for large k.
    kernel = replace_one(kernel,"uint high = (uint)(start >> 32);",
                          "uint high = reduce((uint)(start >> 32),s,row.y);")
    kernel = replace_one(kernel,"ulong minus_one = (ulong)(2*p)*k;",
                          """ulong minus_one = (ulong)(2*p)*(uint)k;
        ulong high_part = (k>>32)*(2*p) + (minus_one>>32);""")
    kernel = replace_one(kernel,"(uint)minus_one,minus_one>>32","(uint)minus_one,high_part")
    arithmetic = (here/"wide.cl").read_text() if mode=="wide" else old_reduction()
    kernel = replace_one(kernel,(s.here/"montgomery.cl").read_text(),arithmetic)
    cpp = replace_one((s.here/"screen.cpp").read_text(),"(Big(1)<<64)",f"(Big(1)<<{limits[mode]})")
    (out/"sieve.h").write_text(host)
    (out/"screen.cpp").write_text(cpp)
    (out/(mode+".cl")).write_text(kernel)
    guarded(["clang++","-std=c++20","-O3","-I.","-isystem","/opt/homebrew/include",
             "screen.cpp","-L/opt/homebrew/lib","-lgmpxx","-lgmp","-framework","OpenCL",
             "-o",mode],out,lock)
    return digest(out/mode)


def analyze(lines,rows,mode,lo,hi):
    require(start<=lo<hi<=1<<limits[mode],"range outside kernel bounds")
    raw = iter(lines)
    powers = positions = checks = 0
    seconds = 0
    hits = []
    for job in controls(mode):
        control = s.decode(next(raw),"control",job,"shared")
        require(control["blocks"]==2 and control["hits"].count(job[3])==2,"control missed")
        checks += control["powers"]
    for job in jobs(rows,lo,hi):
        m,gap,exclude,first,last = job
        probe = s.decode(next(raw),"sample",job,"shared")
        result = s.decode(next(raw),"interval",job,"shared")
        require((result["blocks"],result["positions"])==s.count(job,s.wheel),"wheel gap")
        require(probe["blocks"]==8 and set(probe["hits"])<=set(result["hits"]),"probe mismatch")
        checks += probe["powers"]
        positions += result["positions"]
        powers += result["powers"]
        seconds += result["seconds"]
        for k in result["hits"]:
            q = 6*m*k+1
            require(lo<=q<hi,"hit out of range")
            owner = next(r for r in rows if (q-1)%(12*r["m"])==0)
            require(owner["m"]==m,"wrong owner")
            factors = s.classify(q,rows)
            for row in rows:
                n = row["m"]
                require(gcd(q,pow(4,n,q)-pow(2,n,q)+1)==factors.get(str(n),1),
                        "candidate mismatch")
            hits.append(dict(owner=m,k=k,q=q,power=s.exponent(m,gap,k),factors=factors))
    require(next(raw,None) is None,"trailing output")
    require(positions==s.union_size(rows,lo,hi),"inclusion-exclusion mismatch")
    require(len({h["q"] for h in hits})==len(hits),"duplicate hit")
    return dict(gmp_checks=checks,positions=positions,powers=powers,
                interval_seconds=seconds,hits=sorted(hits,key=lambda h:h["q"]))


def execute(rows,mode,lo,hi,lock,out):
    require(start<=lo<hi<=1<<limits[mode] and hi-lo<=span,"invalid GPU interval")
    trials = controls(mode)+jobs(rows,lo,hi)
    text = "".join(" ".join(map(str,job))+"\n" for job in trials)
    raw,wall = guarded(["./"+mode,mode+".cl"],out,lock,text)
    result = analyze(raw.splitlines(),rows,mode,lo,hi)
    print(mode,lo,hi,result["powers"],"powers",result["gmp_checks"],"GMP checks",
          round(result["interval_seconds"],4),"s",result["hits"],flush=True)
    return dict(mode=mode,lo=lo,hi=hi,wall_seconds=wall,raw=raw.splitlines(),**result)


def save(path,item):
    import os
    import tempfile
    with tempfile.NamedTemporaryFile(mode="w",dir=here,delete=False) as f:
        json.dump(item,f,indent=2)
        f.write("\n")
    tmp = Path(f.name)
    try:
        os.link(tmp,path)
    finally:
        tmp.unlink()


def verify(item,rows):
    parsed = analyze(item["raw"],rows,item["mode"],item["lo"],item["hi"])
    require(all(parsed[k]==item[k] for k in parsed) and
            0<item["interval_seconds"]<=item["wall_seconds"],"incorrect receipt")


def history(rows):
    prior = s.here/"results.json"
    items = []
    for i,path in enumerate(sorted(here.glob("part-*.json"))):
        require(path.name==f"part-{i:04d}.json","nonconsecutive results")
        data = json.loads(path.read_bytes())
        require(data["source"]==sources() and data["previous"]==digest(prior),"broken run chain")
        item = data["interval"]
        require(item["mode"]=="wide" and item["lo"]==start+span*i and
                item["hi"]==item["lo"]+span,"gap in search")
        verify(item,rows)
        items.append(item)
        prior = path
    return items,digest(prior)


def search():
    rows = candidates()
    with s.device() as (lock,out):
        past,previous = history(rows)
        index = len(past)
        lo = start+index*span
        path = here/f"part-{index:04d}.json"
        hashes = sources()
        binary = build("wide",lock,out)
        item = execute(rows,"wide",lo,lo+span,lock,out)
        require(sources()==hashes,"source changed during scan")
        save(path,dict(source=hashes,previous=previous,binary=binary,interval=item))


if __name__=="__main__":
    require(sys.argv[1:]==["--next"],"use --next for one guarded interval")
    search()
