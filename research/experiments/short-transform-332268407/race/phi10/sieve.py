"""Shared order search. Use one low-priority CPU thread, retaining receipts by band."""
from hashlib import sha256
import json
from math import gcd, lcm
from pathlib import Path
import subprocess
import sys
import tempfile
import time

import numpy as np

from family import check, controls, family, prime, residue

HERE = Path(__file__).resolve().parent
ORIGINAL = Path.home()/"Projects/eff-prime-search/factor_interval_montgomery.cpp"
BANDS = [0,48,54,56,58,60]
PRIMES = [r for r in range(3,16385,2) if prime(r)]
SAMPLES = [(4,61681),(16,414721),(20,340801),(40,25601),(100,1074001),(512,61441)]


def header():
    raw = ORIGINAL.read_text()
    pre = raw[:raw.index("// Let B = 2^64.")]
    small = raw[raw.index("struct SmallPowers"):raw.index("static Word parse")]
    check(small.count("uint32_t")==2 and "sieve_limit = 16384" in pre,"power source changed")
    # The LCM exponent can exceed 32 bits for overlapping progressions.
    return pre+small.replace("uint32_t","Word")


def build(folder):
    (folder/"power.hpp").write_text(header())
    exe = folder/"scan"
    subprocess.run(["clang++","-O3","-std=c++20","-Wall","-Wextra","-Werror","-I"+str(folder),
                    str(HERE/"order_sieve.cpp"),"-o",str(exe)],check=True)
    return exe


def jobs(rows,low,high):
    ordered = sorted(rows,key=lambda r:r["a"])
    check(all(x["a"]<y["a"] and x["b"]>=y["b"] for x,y in zip(ordered,ordered[1:])),
          "need a monotone order frontier")
    bound = ordered[-1]["a"]
    prev = None
    for row in ordered:
        m = row["m"]
        first = max(1,((1<<low)-2)//(20*m)+1)
        last = ((1<<high)-2)//(20*m)
        skip = 5**(prev-row["b"]) if prev is not None else 0
        prev = row["b"]
        if skip!=1:
            yield m,first,last,skip,bound-row["a"]


def control_jobs():
    # Include a later order via an earlier progression: 25601 tests m=40
    # using m=20, k=64 and a doubled exponent.
    for m,q in SAMPLES:
        owner = 20 if m==40 else m
        k = (q-1)//(20*owner)
        yield owner,k-1,k+1,0,int(m==40)


def run(exe,work):
    data = "".join(" ".join(map(str,job))+"\n" for job in work)
    start = time.monotonic()
    log = subprocess.check_output([exe],input=data,text=True)
    return log,time.monotonic()-start


def parse(log,work):
    it = iter(log.splitlines())
    entries = []
    for m,first,last,skip,delta in work:
        check(next(it)==f"start {m}","bad job label")
        samples,hits,counts = [],[],{}
        for line in it:
            if line=="end":
                break
            label,*parts = line.split()
            values = list(map(int,parts))
            if label=="count":
                e,total,checksum = values
                check(e not in counts,"duplicate counts")
                counts[e] = (total,checksum)
                continue
            q,e = values[:2]
            k,rem = divmod(q-1,20*m)
            check(not rem and first<=k<=last and (not skip or k%skip),"out of band")
            check(e==10*m*min(1<<delta,k&-k),"bad LCM")
            if label=="hit":
                check(pow(2,e,q)==1,"incorrect hit")
                hits.append(q)
            else:
                check(label=="sample" and pow(2,-e,q)==values[2],"reference mismatch")
                samples.append(q)
        else:
            raise ValueError("short transcript")
        check(len(samples)>=sum(n>0 for n,s in counts.values()),"missing probes")
        entries.append((samples,hits,counts))
    check(next(it,None) is None,"excess job data")
    return entries


def independent(job):
    # Independently sieve the whole multiplier interval in chunks. Count
    # multiples of 2^d cumulatively, then subtract adjacent counts and sums.
    m,first,last,skip,delta = job
    stride = 20*m
    strikes = [(r,(-pow(stride,-1,r))%r) for r in PRIMES if stride%r]
    if skip:
        strikes.append((skip,0))
    totals = [0]*(delta+1)
    sums = [0]*(delta+1)
    for low in range(first,last+1,1<<23):
        width = min(last+1-low,1<<23)
        mask = np.ones(width,dtype=np.uint8)
        for r,t in strikes:
            mask[(t-low)%r::r] = 0
        for d in range(delta+1):
            multiple = 1<<d
            start = (-low)%multiple
            positions = np.flatnonzero(mask[start::multiple])
            totals[d] += len(positions)
            sums[d] += int(positions.sum())*multiple+len(positions)*(low+start)
    totals.append(0)
    sums.append(0)
    return {10*m<<d:(totals[d]-totals[d+1],stride*(sums[d]-sums[d+1])%(1<<64))
            for d in range(delta+1)}


def verify(log,work,rows,low,high):
    matched = set()
    details = []
    for job,(samples,hits,counts) in zip(work,parse(log,work),strict=True):
        check(counts==independent(job),"sieve counts or multiplier sums differ")
        m,first,last,skip,delta = job
        raw = last-first+1
        if skip:
            raw -= last//skip-(first-1)//skip
        for q in hits:
            check((1<<low)<=q<(1<<high),"modulus outside band")
            for row in rows:
                n = row["m"]
                f = gcd(q,residue(n,q))
                if f>1:
                    check(1<f<1<<high and residue(n,f)==0 and f.bit_length()<n,"invalid divisor")
                    matched.add((n,f))
        details.append(dict(owner=m,positions=raw,powers=sum(n for n,s in counts.values()),
                            checked=len(samples),hits=hits))
    # Inclusion-exclusion gives the same union size without using ownership.
    terms = {}
    for row in rows:
        stride = 20*row["m"]
        for old,weight in list(terms.items()):
            key = lcm(old,stride)
            terms[key] = terms.get(key,0)-weight
        terms[stride] = terms.get(stride,0)+1
    def count(s):
        return ((1<<high)-2)//s-max(0,((1<<low)-2)//s)
    union = sum(weight*count(s) for s,weight in terms.items())
    check(union==sum(x["positions"] for x in details),"wrong progression union")
    lost = {m for m,q in matched}
    return dict(from_bit=low,to_bit=high,raw=sum(count(20*r["m"]) for r in rows),union=union,
                powers=sum(x["powers"] for x in details),samples=sum(x["checked"] for x in details),
                factors=[list(pair) for pair in sorted(matched)],
                survivors=[r["m"] for r in rows if r["m"] not in lost],details=details)


def search(high,record):
    check(high in BANDS[1:],"unsupported interval")
    low = BANDS[BANDS.index(high)-1]
    case = family()
    active = [r for r in case if not r["factor5"]]
    if low:
        previous = json.loads((HERE/f"band{low}.json").read_bytes())
        check(previous["family"]==case and previous["to_bit"]==low,"different prior search")
        active = [r for r in active if r["m"] in previous["survivors"]]
    work = list(jobs(active,low,high))
    tests = list(control_jobs())
    path = HERE/f"band{high}.json"
    if record:
        check(not path.exists(),"band already recorded")
        with tempfile.TemporaryDirectory() as tmp:
            exe = build(Path(tmp))
            control_log,_ = run(exe,tests)
            trial_log,elapsed = run(exe,work)
    else:
        old = json.loads(path.read_bytes())
        control_log,trial_log,elapsed = old["control_log"],old["trial_log"],old["elapsed"]
    check(len(set(SAMPLES))==6,"control list")
    for job,(m,q),(samples,hits,counts) in zip(tests,SAMPLES,parse(control_log,tests),strict=True):
        check(q in hits and residue(m,q)==0 and counts==independent(job),"lost control")
    result = verify(trial_log,work,active,low,high)
    result.update(family=case,small=controls(),elapsed=elapsed,control_log=control_log,trial_log=trial_log,
                  power_sha256=sha256(header().encode()).hexdigest(),
                  driver_sha256=sha256((HERE/"order_sieve.cpp").read_bytes()).hexdigest())
    if record:
        with path.open("x") as f:
            json.dump(result,f,indent=2)
            f.write("\n")
    check(result==json.loads(path.read_bytes()),"replay differs")
    print({k:result[k] for k in ("to_bit","raw","union","powers","samples","elapsed","factors","survivors")})


if __name__=="__main__":
    check(len(sys.argv) in (2,3) and sys.argv[2:] in ([],["--record"]),"usage: sieve.py bits [--record]")
    search(int(sys.argv[1]),len(sys.argv)==3)
