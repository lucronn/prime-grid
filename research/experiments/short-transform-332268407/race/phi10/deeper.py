"""Extend division through 51 bits for the Phi_10 bases admitted by packed.py."""
from hashlib import sha256
from math import isqrt
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import time

import numpy as np

from criteria import HERE, M, axes, candidate, check, packed_rows, read_ledger
from cyclotomic_quartets import residue

PROJECT = Path.home()/"Projects/eff-prime-search"
STEP = 10*M
SMALL = [p for p in range(3,16384,2) if STEP%p and all(p%d for d in range(3,isqrt(p)+1,2))]
STRIKES = [(p,-pow(STEP,-1,p)%p) for p in SMALL]


def intervals(lo,hi):
    # Every possible prime factor exceeds 16384. Retaining composite moduli
    # with no small factor is harmless because we test the polynomial directly.
    first = max(1,((1<<lo)-2)//STEP+1)
    stop = ((1<<hi)-2)//STEP+1
    width = 1<<20
    for start in range(first,stop,width):
        end = min(stop,start+width)
        mask = np.ones(end-start,dtype=np.bool_)
        for p,root in STRIKES:
            mask[(root-start)%p::p] = False
        yield (np.flatnonzero(mask)+start).astype("<u4")


def evaluate(exe, values, rows, lo, hi):
    cases = [candidate(values,r) for b,r,t in rows]
    check(all(b==c["B"] for (b,r,t),c in zip(rows,cases,strict=True)), "rank mismatch")
    header = values[:14]+[len(cases)]+[v for c in cases for v in c["indices"]]
    digest = sha256()
    count = total = 0
    start = time.monotonic()
    with tempfile.TemporaryFile() as f:
        f.write((" ".join(map(str,header))+"\n").encode())
        for block in intervals(lo,hi):
            digest.update(block)
            count += len(block)
            total += int(block.sum())
            f.write(block)
        f.seek(0)
        log = subprocess.check_output([exe],stdin=f,text=True,timeout=90)
    elapsed = time.monotonic()-start
    lines = log.splitlines()
    check(lines.pop()==f"total {count} {total}", "progression totals")
    samples = 0
    hits = []
    first = {}
    for line in lines:
        op,*fields = line.split()
        i,q,*value = map(int,fields)
        c = cases[i]
        check((1<<lo)<=q<(1<<hi) and (q-1)%STEP==0, "bad modulus")
        reference = residue(10,c["B"],q)
        if op=="check":
            check(value==[reference] and i==samples%len(cases),"bad residue sample")
            samples += 1
        else:
            check(op=="factor" and reference==0 and not value,"false factor")
            hits.append(dict(rank=c["rank"],B=c["B"],q=q))
            first.setdefault(c["rank"],q)
    check(samples==(count+8190)//8191, "missing samples")
    if lo==0:
        prior = {r:2*M*t+1 for b,r,t in rows if t}
        check(first==prior,"existing trial factors differ")
    result = dict(lo=lo,hi=hi,moduli=count,index_sum=total,samples=samples,
                  input_sha256=digest.hexdigest(),output_sha256=sha256(log.encode()).hexdigest(),
                  cases=len(cases),factors=hits,remaining=[c["rank"] for c in cases if c["rank"] not in first])
    print(lo,hi,count,samples,len(first),len(result["remaining"]),elapsed,flush=True)
    return result,elapsed


def main():
    check(sys.argv[1:] in ([],["--record"]), "usage: deeper.py [--record]")
    report = json.loads((HERE/"paired/summary.json").read_bytes())["result"]
    values = axes()
    rows = packed_rows(values,read_ledger(report,10))
    check(len(rows)==57 and report["axes"]==values and report["upper_exclusive"]==1<<44,
          "wrong filter stage")
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp)/"direct"
        subprocess.run(["clang++","-std=c++20","-O3","-Wall","-Wextra","-Werror",
                        "-isystem","/opt/homebrew/include","-I",PROJECT,HERE/"deeper.cpp",
                        "-o",exe],check=True)
        control,t0 = evaluate(exe,values,rows,0,44)
        deeper,t1 = evaluate(exe,values,[row for row in rows if not row[2]],44,51)
    print(deeper["factors"])
    path = HERE/"deeper.json"
    result = dict(control=control,deeper=deeper)
    if sys.argv[1:]:
        with path.open("x") as f:
            json.dump(dict(result=result,seconds=[t0,t1]),f,indent=2)
            f.write("\n")
    check(result==json.loads(path.read_bytes())["result"], "extension differs")


if __name__=="__main__":
    main()
