"""Check the fixed-shift subfamily with an outer-pair/inner-pair join."""
from bisect import bisect_right
from hashlib import sha256
from itertools import combinations
from math import comb, isqrt, prod
from pathlib import Path
import gzip
import json
import struct
import subprocess
import sys

from family import PROJECT, L, check, digits, limits, odd

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent/"next-prefix"), str(PROJECT)]
import prefixes
from gfn_quartets import axes, progression

STRIDE = 2*L


def fixed():
    data = json.loads((HERE/"family.json").read_bytes())
    bounds = limits()
    check(data["bounds"]==bounds, "family inputs changed")
    primes = [p for p in range(5,954,2) if all(p%i for i in range(3,isqrt(p)+1,2))]
    rows = []
    for i,j,k in combinations(range(len(primes)),3):
        triple = primes[i]*primes[j]*primes[k]
        if triple*primes[k] >= bounds["D_max"]:
            continue
        begin = bisect_right(primes,(bounds["D_min"]-1)//triple,lo=k+1)
        end = bisect_right(primes,bounds["D_max"]//triple,lo=begin)
        rows.extend((triple*primes[l],i,j,k,l) for l in range(begin,end))
    rows.sort()
    check(len(rows)==len({r[0] for r in rows})==data["normalized"]["fixed_carry"],
          "independent tuple enumeration differs")
    check(rows[0][0]==data["normalized"]["smallest_fixed"]["D"],"minimum differs")
    return primes,rows


def compare_old(primes, rows, factors, bound):
    path = HERE.parent/"through44-factors.u32le.gz"
    old = gzip.decompress(path.read_bytes())
    previous = json.loads((HERE.parent/"through44-summary.json").read_bytes())["result"]
    check(sha256(old).hexdigest()==previous["factor_sha256"], "old ledger differs")
    table = {odd(x):(i,x) for i,x in enumerate(axes())}
    overlap = {}
    for r,(d,*indices) in enumerate(rows):
        entries = [table[primes[j]] for j in indices if primes[j] in table]
        if len(entries)!=4 or prod(x for _,x in entries)!=d<<53:
            continue
        rank = sum(comb(i,j) for j,(i,_) in enumerate(sorted(entries),1))
        t, = struct.unpack_from("<I",old,rank*4)
        check(factors[r]==(t if t*STRIDE+1<bound else 0), "old minimum factor differs")
        overlap[r] = rank
    check(len(overlap)==217, "overlap changed")
    return overlap


def evaluate(bound, launch):
    primes,rows=fixed()
    qs=progression(bound)
    ledger = HERE/"fixed.u32le.gz"
    if launch:
        source = " ".join(map(str,primes))+"\n"+str(len(rows))+"\n"
        source += "".join(f"{i} {j} {k} {l}\n" for _,i,j,k,l in rows)
        source += "\n".join(map(str,qs))+"\n"
        result = subprocess.run([HERE/"pairs"], input=source.encode(), capture_output=True, timeout=20)
        check(result.returncode==0, result.stderr.decode())
        count,hits,found,elapsed = result.stderr.decode().split()
        check(int(count)==len(qs) and float(elapsed)>0, "prime stream truncated")
        raw=result.stdout
        print("C++",result.stderr.decode().strip(),flush=True)
    else:
        raw = gzip.decompress(ledger.read_bytes())
    factors = struct.unpack(f"<{len(rows)}I",raw)
    prime_set = set(qs)
    excluded = 0
    for (d,*_),t in zip(rows,factors):
        if t:
            q=t*STRIDE+1
            check(q in prime_set and pow(d<<53,L,q)==q-1,"incorrect factor")
            excluded+=1
    overlap = compare_old(primes,rows,factors,bound)
    for i in range(0,len(rows),len(rows)//8):
        d=rows[i][0]
        first=next(((q-1)//STRIDE for q in qs if pow(d<<53,L,q)==q-1),0)
        check(factors[i]==first, "direct sample differs")
    i=next(j for j,t in enumerate(factors) if not t and j not in overlap)
    d,*indices=rows[i]
    b=d<<53
    check(b%3 and d<1<<53 and digits(b)>=100_000_000,"invalid candidate")
    leading=dict(index=i,D=d,B=b,primes=[primes[j] for j in indices],digits=digits(b))
    data=dict(limit=bound,trial_primes=len(qs),candidates=len(rows),excluded=excluded,
              survivors=len(rows)-excluded,overlap=len(overlap),
              surviving_overlap=sum(not factors[j] for j in overlap),leading=leading,
              new_survivors=sum(not t and j not in overlap for j,t in enumerate(factors)),
              ledger_sha256=sha256(raw).hexdigest(),source_sha256=sha256((HERE/"pairs.cpp").read_bytes()).hexdigest())
    print(data)
    if bound != 1<<44:
        return
    schedule=prefixes.case(dict(rank="fixed-"+str(i),B=b,digits=leading["digits"]))
    output=HERE/"fixed.json"
    if launch:
        check(int(found)==excluded and int(hits)>=excluded,"hit count differs")
        if not ledger.exists():
            with ledger.open("xb") as stream:
                stream.write(gzip.compress(raw,mtime=0))
        if not output.exists():
            with output.open("x") as stream:
                json.dump(dict(**data,hits=int(hits),seconds=float(elapsed)),stream,indent=2)
        path=HERE/"schedule.json"
        if not path.exists():
            with path.open("x") as stream:
                json.dump(schedule,stream,indent=2)
    saved=json.loads(output.read_bytes())
    check(all(saved[k]==v for k,v in data.items()) and saved["hits"]>=excluded
          and saved["seconds"]>0 and gzip.decompress(ledger.read_bytes())==raw,"replay mismatch")
    check(json.loads((HERE/"schedule.json").read_bytes())==schedule,"prefix mismatch")


if __name__=="__main__":
    check(sys.argv[1:] in ([],["--record"],["--sample"]), "usage: screen.py [--record|--sample]")
    evaluate(1<<40 if "--sample" in sys.argv else 1<<44, bool(sys.argv[1:]))
