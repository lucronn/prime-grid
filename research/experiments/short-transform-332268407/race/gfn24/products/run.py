"""Shared factor tests for generalized Fermat numbers (xy)^(2^24)+1."""
from array import array
from functools import lru_cache
import gzip
from hashlib import sha256
import json
from math import ceil
import os
from pathlib import Path
from statistics import mean
import sys
import tempfile

import family_product as fp
from family_product import family
from family import L,require
import screen as reference
from sieve import digest,guarded

here = Path(__file__).resolve().parent
parent = here.parent
stride = 2*L
xs,ys = fp.axes()
axis = xs+ys+[1]
products = [x*y for x in xs for y in ys+[1]]
limit = 16384
cuts = [1]+reference.cuts


def initial():
    # Keep one representative pair per eligible base for the direct
    # timing. The shared search always covers every representation.
    lookup = {}
    for pair,b in enumerate(products):
        if pair%128!=127:
            lookup.setdefault(b,pair)
    return {b:lookup[b] for b in fp.candidates()}


def sources():
    paths = [here/name for name in ("run.py","family_product.py","driver.cpp","join.cl","inverse.cl","direct.cl")]
    return dict(reference.sources(),**{p.name:digest(p) for p in paths})


def build(out,lock):
    src = reference.prime_host.read_text()
    header = src[:src.index("std::vector<U> primes()")]+src[src.index("struct Gpu {"):src.index("struct Run {")]
    common = (parent/"batch.cpp").read_text().split("struct Batch {")[0]
    (out/"gpu.h").write_text(header+common.replace('#include "gpu.h"',""))
    square = reference.montgomery.read_text().split("// All k in a shared")[0]
    parts = [(here/name).read_text() for name in ("join.cl","inverse.cl","direct.cl")]
    (out/"batch.cl").write_text("\n".join([square,*parts]))
    guarded(["clang++","-std=c++20","-O3","-I.","-I"+str(parent),"-isystem","/opt/homebrew/include",
             here/"driver.cpp","-L/opt/homebrew/lib","-lgmpxx","-lgmp","-framework","OpenCL","-o","driver"],out,lock)
    return digest(out/"driver")


@lru_cache(maxsize=1)
def small():
    return [(q-1)//stride for q in family.prime_progression(42)]


def invoke(out,lock,i,active):
    first,stop = cuts[i:i+2]
    rows = [axis,list(active.values())]
    if not i:
        rows.append(small())
    text = "".join(" ".join(map(str,[len(row),*row]))+"\n" for row in rows)
    return guarded(["./driver","batch.cl",str(first),str(stop)],out,lock,text)


@lru_cache(maxsize=1)
def fingerprints():
    _,_,history,_ = reference.history()
    require(len(history)+2==len(cuts),"parent sieve incomplete")
    keys = array("I",small())
    return [(len(keys),sha256(keys.tobytes()).hexdigest())]+[
            (item["primes"],item["sha256_k"]) for item in history]


def decode(line,name,first,stop,count,active):
    tokens = line.split()
    primes,powers = map(int,tokens[1:3])
    seconds = float(tokens[3])
    n = int(tokens[4])
    require(tokens[0]==name and count==primes and 0<seconds<=25 and
            0<=n<=limit and len(tokens)==5+2*n,"bad output for "+name)
    if name in ("warm","direct"):
        groups = ceil(len(active)/127)
        require(primes*groups<=powers<=primes*(groups+len(active)),"invalid direct count")
    else:
        require(powers==256*primes,"missing table entry")
    hits = list(zip(map(int,tokens[5::2]),map(int,tokens[6::2]),strict=True))
    require(hits==sorted(set(hits)),"duplicate pair")
    for k,pair in hits:
        require(first<=k<stop and 0<=pair<len(products),"invalid index")
        q = stride*k+1
        b = products[pair]
        require(family.factor_test(b,q),"factor failed modular check")
        if name in ("warm","direct"):
            require(active.get(b)==pair,"wrong direct representation")
    return dict(powers=powers,seconds=seconds,hits=hits)


def compare(raw,first,stop,active,checked):
    # Timed runs hold the prime set and active candidate set fixed. The
    # two shared kernels also report redundant pairs and inactive bases.
    warm = decode(next(raw),"warm",first,stop,256,active)
    def filtered(hits):
        return [(k,j) for k,j in hits if active.get(products[j])==j]
    require(warm["hits"]==filtered(checked),"warmup mismatch")
    order = ("direct","join","inverse","inverse","join","direct")
    tests = {mode:[] for mode in order}
    size = 65536
    for mode in order:
        tests[mode].append(decode(next(raw),mode,first,stop,size,active))
    matches = tests["inverse"][0]["hits"]
    relevant = filtered(matches)
    for mode,pair in tests.items():
        require(pair[0]["powers"]==pair[1]["powers"] and
                all(test["hits"]==(relevant if mode=="direct" else matches) for test in pair),
                "different matches between kernels")
    timings = {k:[test["seconds"] for test in v] for k,v in tests.items()}
    averages = {k:mean(t) for k,t in timings.items()}
    return dict(primes=size,bases=len(active),active_hits=len(relevant),
                affected_bases=len({j for k,j in relevant}),all_pair_hits=len(matches),
                powers={k:v[0]["powers"] for k,v in tests.items()},
                seconds=timings,averages=averages,speedup=averages["direct"]/averages["inverse"])


def parse(i,lines,active):
    first,stop = cuts[i:i+2]
    n,sha = fingerprints()[i]
    raw = iter(lines)
    tag,lo,hi,total,seconds,checksum = next(raw).split()
    require(tag=="primes" and (int(lo),int(hi),int(total),checksum)==(first,stop,n,sha),
            "progression fingerprint mismatch")
    label,*indices = next(raw).split()
    sample = set(map(int,indices))
    require(label=="sample" and len(sample)==len(indices)==256 and min(sample)>=first
            and max(sample)<stop,"invalid audit range")
    inv = decode(next(raw),"audit",first,stop,256,active)
    tree = decode(next(raw),"tree",first,stop,256,active)
    require(tree["hits"]==inv["hits"],"audit mismatch")
    benchmark = compare(raw,first,stop,active,inv["hits"]) if i==1 else None
    band = decode(next(raw),"interval",first,stop,n,active)
    require(next(raw,None) is None,"trailing data")
    hits = band["hits"]
    require([h for h in hits if h[0] in sample]==inv["hits"],"sample mismatch")
    for k in sample.union(k for k,j in hits):
        reference.prime_test(stride*k+1)
    chosen = {}
    evidence = set()
    for k,j in hits:
        b = products[j]
        if b in active:
            evidence.add((k,b))
            chosen.setdefault(b,stride*k+1)
    require(evidence=={(k,products[j]) for k,j in hits if active.get(products[j])==j},
            "duplicate representations disagree")
    result = dict(first_k=first,stop_k=stop,primes=n,sha256_k=sha,initial=len(active),
                  rejected=len(chosen),divisors=len(evidence),remaining=len(active)-len(chosen),
                  raw_pairs=len(hits),table_powers=band["powers"],prime_seconds=float(seconds),
                  search_seconds=band["seconds"],comparison=benchmark)
    return result,chosen


def save(path,data):
    encoded = (json.dumps(data,indent=2)+"\n").encode()
    if path.suffix==".gz":
        encoded = gzip.compress(encoded,mtime=0)
    with tempfile.NamedTemporaryFile(dir=here,delete=False) as f:
        f.write(encoded)
    tmp = Path(f.name)
    try:
        os.link(tmp,path)
    finally:
        tmp.unlink()


def history():
    active = initial()
    factors = {}
    previous = digest(parent/"band-09.json")
    results = []
    files = sorted(here.glob("interval-*.json.gz"))
    hashes = sources()
    for i,path in enumerate(files):
        require(path==here/f"interval-{i:02d}.json.gz" and i<len(cuts)-1,"interval gap")
        doc = json.loads(gzip.decompress(path.read_bytes()))
        require(doc["sources"]==hashes and doc["previous"]==previous,"inputs changed")
        result,chosen = parse(i,doc["lines"],active)
        require(doc["summary"]==result and doc["wall_seconds"]>=result["search_seconds"],
                "timing or result mismatch")
        results.append(dict(**result,wall_seconds=doc["wall_seconds"]))
        for b,q in chosen.items():
            del active[b]
            factors[b]=q
        previous = digest(path)
    return active,factors,results,previous


def run_next():
    with reference.s.device() as (lock,out):
        active,_,past,previous = history()
        i = len(past)
        require(i+1<len(cuts),"all intervals recorded")
        inputs = sources()
        binary = build(out,lock)
        raw,wall = invoke(out,lock,i,active)
        result,_ = parse(i,raw.splitlines(),active)
        require(inputs==sources(),"source changed during job")
        data = dict(sources=inputs,previous=previous,binary=binary,program=digest(out/"batch.cl"),
                    wall_seconds=wall,lines=raw.splitlines(),summary=result)
        save(here/f"interval-{i:02d}.json.gz",data)
    print(i,result["primes"],"primes",result["initial"],"bases",result["rejected"],"eliminated",
          result["remaining"],"survivors",round(wall,3),"s",flush=True)
    if result["comparison"]:
        print(result["comparison"])


def check_first_interval():
    # CPU cross-check of the entire first interval. Use exact negative
    # powers directly, without the GPU inverse table or product tree.
    doc = json.loads(gzip.decompress((here/"interval-00.json.gz").read_bytes()))
    actual = doc["lines"][-1].split()
    hits = list(zip(map(int,actual[5::2]),map(int,actual[6::2]),strict=True))
    expected = []
    for k in small():
        q = k*stride+1
        targets = {}
        for j,y in enumerate(ys+[1]):
            targets.setdefault(-pow(y,-L,q)%q,[]).append(j)
        for i,x in enumerate(xs):
            v = pow(x,L,q)
            expected.extend((k,i*128+j) for j in targets.get(v,()))
    require(expected==hits,"independent first-interval sieve failed")
    return len(expected)


def summary():
    active,rejected,logs,last = history()
    control = fp.controls()
    require(len(active)+len(rejected)==control["candidates"],"missing base")
    for b,q in rejected.items():
        r = b
        for _ in range(24):
            r = r*r%q
        require(1<q<1<<56 and r==q-1,"bad composite certificate")
    for b,j in active.items():
        proof = fp.witness(xs[j//128],ys[j%128])
        f = proof["order_base"]
        require(proof["B"]==b and b%f==0 and f*f>b,"bad witness domain")
    totals = {k:sum(row[k] for row in logs) for k in
              ("primes","table_powers","divisors","raw_pairs","wall_seconds","search_seconds")}
    totals.update(eligible=control["candidates"],rejected=len(rejected),survivors=len(active),
                  upper=stride*cuts[len(logs)],bands=len(logs),first_B=min(active),
                  first_digits=family.digits(min(active)),sampled_primes=256*len(logs),
                  gmp_power_checks=2*256*256*len(logs),terminal_sha256=last)
    return dict(totals=totals,controls=control,bands=logs,survivors=list(active),
                first_factor={str(b):rejected[b] for b in sorted(rejected)})


if __name__=="__main__":
    require(sys.argv[1:] in ([],["--next"],["--seal"],["--audit-small"]),"invalid arguments")
    target = here/"summary.json"
    if sys.argv[1:]==["--next"]:
        run_next()
    elif sys.argv[1:]==["--audit-small"]:
        print(check_first_interval(),"matches in CPU replay")
    else:
        report = summary()
        if sys.argv[1:]==["--seal"]:
            require(len(report["bands"])==len(cuts)-1,"incomplete search")
            save(target,report)
        elif target.exists():
            require(report==json.loads(target.read_bytes()),"summary mismatch")
        print(json.dumps(report["totals"],indent=2))
        if len(report["bands"])>1:
            print(report["bands"][1]["comparison"])
