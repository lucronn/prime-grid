"""Share exact progression primes and one scaled reference across GFN bases."""
from array import array
from hashlib import sha256
import json
import os
from pathlib import Path
from statistics import mean
import sys
import tempfile

import family
from family import L, require
here = Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/"phi6/union64"))
import shared as s
from sieve import guarded, digest, project

stride = 2*L
cuts = [1<<17,1<<23,1<<26]+[j<<28 for j in range(1,9)]
prime_host = project/"pm1_complement.cpp"
montgomery = s.here/"montgomery.cl"


def sources():
    files = [here/name for name in ("family.py","family.json","primes.h","screen.py","batch.cpp","batch.cl")]
    files += [prime_host,montgomery,s.here/"shared.py",s.here.parent/"sieve.py"]
    return {f.name:digest(f) for f in files}


def verified_family():
    data = json.loads(family.OUT.read_bytes())
    require(data["source_sha256"]==digest(here/"family.py") and
            data["candidates"]==family.family() and data["upper_bits"]==42,"family changed")
    known = {int(b):q for b,q in data["factors"].items()}
    survivors = data["survivors"]
    require(all(family.factor_test(b,q) and q<1<<42 for b,q in known.items()),"bad small factors")
    require([r["B"] for r in data["candidates"] if r["B"] not in known]==survivors,
            "invalid initial survivors")
    return known,survivors


def build(out,lock):
    src = prime_host.read_text()
    header = src[:src.index("std::vector<U> primes()")]+src[src.index("struct Gpu {"):src.index("struct Run {")]
    (out/"gpu.h").write_text(header)
    square = montgomery.read_text().split("// All k in a shared")[0]
    (out/"batch.cl").write_text(square+(here/"batch.cl").read_text())
    guarded(["clang++","-std=c++20","-O3","-I.","-isystem","/opt/homebrew/include",
             here/"batch.cpp","-L/opt/homebrew/lib","-lgmpxx","-lgmp","-framework","OpenCL","-o","batch"],out,lock)
    return digest(out/"batch")


def prime_test(q):
    # Deterministic Miller-Rabin on the 64-bit domain. Used as a second
    # check on sampled progression primes and each reported divisor.
    require(q<1<<64 and q%stride==1 and q>2,"bad q")
    odd = q-1
    while not odd&1:
        odd >>= 1
    for a in (2,325,9375,28178,450775,9780504,1795265022):
        if not a%q:
            continue
        x = pow(a,odd,q)
        if x in (1,q-1):
            continue
        for _ in range(((q-1)//odd).bit_length()-2):
            x = x*x%q
            if x==q-1:
                break
        else:
            raise ValueError(f"composite in prime list: {q}")


def decode(line,name,filtered,bases,count,first,stop):
    fields = line.split()
    require(fields[0]==name and int(fields[1])==filtered,"incorrect pass")
    n,size,powers = map(int,fields[2:5])
    seconds = float(fields[5])
    hits = int(fields[6])
    require(n==count and size==len(bases) and 0<=powers<=n*size and seconds>0,"bad totals")
    require(filtered or powers==n*size,"unfiltered run incomplete")
    require(len(fields)==7+2*hits,"missing hits")
    pairs = []
    for j in range(7,len(fields),2):
        b,k = map(int,fields[j:j+2])
        q = stride*k+1
        require(first<=k<stop and b in bases and family.factor_test(b,q),"invalid factor")
        prime_test(q)
        require(pow(b,L//2,q)**2%q==q-1 and pow(b,(q-1)//2,q)==(-1)**k%q,
                "incorrect order or Euler class")
        pairs.append((b,k))
    require(pairs==sorted(set(pairs)),"duplicate factor")
    return dict(powers=powers,seconds=seconds,pairs=pairs)


def analyze(i,known,bases,lines):
    raw = iter(lines)
    first,stop = cuts[i:i+2]
    keys = sorted({(q-1)//stride for q in known.values()})
    controls = decode(next(raw),"control",1,known,len(keys),1,cuts[0])
    expected = [(b,k) for b in sorted(known) for k in keys if family.factor_test(b,stride*k+1)]
    require(controls["pairs"]==expected,"failed positive control")
    label,lo,hi,n,seconds,sha = next(raw).split()
    n = int(n)
    require(label=="primes" and int(lo)==first and int(hi)==stop and 256<=n<=stop-first and
            len(bytes.fromhex(sha))==32 and float(seconds)>0,"bad progression")
    label,*sample = next(raw).split()
    sample = list(map(int,sample))
    require(label=="sampled" and len(sample)==256 and sample==sorted(set(sample)) and
            first<=sample[0]<=sample[-1]<stop,"bad prime sample")
    for k in sample:
        prime_test(stride*k+1)
    probe = decode(next(raw),"sample",1,bases,256,first,stop)
    samples = [probe]
    if i==0:
        samples.append(decode(next(raw),"sample",0,bases,256,first,stop))
    modes = (0,1,1,0) if i==0 else (1,)
    runs = [decode(next(raw),"full",mode,bases,n,first,stop) for mode in modes]
    require(next(raw,None) is None,"unparsed output")
    selected = runs[modes.index(1)]
    require(all(x["pairs"]==selected["pairs"] for x in runs),"filtered hits differ")
    require(all(x["powers"]==selected["powers"] for mode,x in zip(modes,runs) if mode),
            "filter not reproducible")
    require(all(x["pairs"]==[(b,k) for b,k in selected["pairs"] if k in sample]
                for x in samples),"sample result mismatch")
    comparison = None
    if i==0:
        plain_time = mean(runs[j]["seconds"] for j in (0,3))
        filtered_time = mean(runs[j]["seconds"] for j in (1,2))
        comparison = dict(plain_seconds=plain_time,filtered_seconds=filtered_time,
                          time_ratio=plain_time/filtered_time,positive_controls=len(expected))
    factors = {}
    for b,k in selected["pairs"]:
        factors.setdefault(str(b),[]).append(stride*k+1)
    return dict(first_k=first,stop_k=stop,primes=n,prime_seconds=float(seconds),sha256_k=sha,
                bases=bases,unfiltered=n*len(bases),selected=selected["powers"],
                reference_powers=n,kernel_seconds=selected["seconds"],comparison=comparison,
                gmp_checks=len(known)*len(keys)+256*len(bases)*len(samples),factors=factors,
                survivors=[b for b in bases if str(b) not in factors])


def independent(first):
    # A separate byte sieve uses ordinary modular inverses instead of
    # the batched wheel and Newton roots from primes.h.
    ks = array("I",((q-1)//stride for q in family.prime_progression(48) if q>1<<42))
    require(ks.itemsize==4 and len(ks)==first["primes"] and
            sha256(ks.tobytes()).hexdigest()==first["sha256_k"],"48-bit prime list differs")


def history():
    known,bases = verified_family()
    prior = digest(family.OUT)
    results = []
    for i,path in enumerate(sorted(here.glob("band-*.json"))):
        require(path==here/f"band-{i:02d}.json" and i+1<len(cuts),"nonconsecutive band")
        item = json.loads(path.read_bytes())
        require(item["source"]==sources() and item["previous"]==prior,"broken input chain")
        result = analyze(i,known,bases,item["raw"])
        require(result==item["result"] and item["wall_seconds"]>=result["kernel_seconds"],
                "incorrect recorded interval")
        results.append(dict(**result,wall_seconds=item["wall_seconds"]))
        prior = digest(path)
        bases = result["survivors"]
    return known,bases,results,prior


def scan():
    with s.device() as (lock,out):
        known,bases,past,prior = history()
        i = len(past)
        require(i+1<len(cuts),"all planned intervals covered")
        hashes = sources()
        binary = build(out,lock)
        first,stop = cuts[i:i+2]
        text = ""
        for row in (sorted(known),sorted({(q-1)//stride for q in known.values()}),bases):
            text += " ".join(map(str,[len(row),*row]))+"\n"
        raw,wall = guarded(["./batch","batch.cl",str(first),str(stop),"search" if i else "compare"],
                           out,lock,text)
        result = analyze(i,known,bases,raw.splitlines())
        if i==0:
            independent(result)
        require(hashes==sources(),"inputs changed")
        doc = dict(source=hashes,previous=prior,binary=binary,wall_seconds=wall,
                   raw=raw.splitlines(),result=result)
        with tempfile.NamedTemporaryFile(mode="w",dir=here,delete=False) as f:
            json.dump(doc,f,indent=2)
            f.write("\n")
        scratch = Path(f.name)
        try:
            os.link(scratch,here/f"band-{i:02d}.json")
        finally:
            scratch.unlink()
    print(i,first,stop,result["primes"],"primes",result["selected"],"base powers",
          round(wall,4),"s",len(bases),"->",len(result["survivors"]),result["factors"])
    if i==0:
        print(result["comparison"])


def report(audit):
    known,bases,items,prior = history()
    if audit:
        require(json.loads(family.OUT.read_bytes())==json.loads(json.dumps(family.record())),
                "small sieve replay failed")
        if items:
            independent(items[0])
    factors = {str(b):[q] for b,q in known.items()}
    for item in items:
        require(not factors.keys() & item["factors"].keys(),"duplicate elimination")
        factors.update(item["factors"])
    require(len(factors)+len(bases)==len(family.family()),"missing candidates")
    totals = {key:sum(x[key] for x in items) for key in
              ("primes","unfiltered","selected","gmp_checks","reference_powers","wall_seconds")}
    return dict(**totals,through=stride*cuts[len(items)],bands=len(items),
                known=len(known),excluded=len(factors),survivors=len(bases),
                smallest=bases[0],smallest_digits=family.digits(bases[0]),
                terminal_sha256=prior,comparison=items[0]["comparison"] if items else None)


if __name__=="__main__":
    require(sys.argv[1:] in ([],["--next"],["--audit"]),"expected --next, --audit or no option")
    if sys.argv[1:]==["--next"]:
        scan()
    else:
        print(json.dumps(report(bool(sys.argv[1:])),indent=2))
