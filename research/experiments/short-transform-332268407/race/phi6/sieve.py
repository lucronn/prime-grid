"""Reuse the checked trial factor sieve for the power 2^(3m) = -1 (mod q)."""
import fcntl
from hashlib import sha256
import json
from math import gcd
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import time

from criterion import algebraic_split, controls, factor_test, family, require

here = Path(__file__).resolve().parent
project = Path.home()/"Projects/eff-prime-search"
sys.path.insert(0,str(here.parents[1]))
import idle_search

known = [(162,5),(1728,486),(268435456,48)]
keller = "http://www.prothsearch.com/GFNsmall.html"
wheel = 4620
width = 8192
tiers = (0,48,56,60,62,64)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def shaders():
    host = (project/"pm1_complement.cpp").read_text().split("void control(Gpu& gpu,")[0]
    kernel = (project/"pm1_complement.cl").read_text()
    old = "    U mod8=(2*p*m*U(r)+1)&7;\n    return (mod8==1 || mod8==7)"
    require(host.count(old)==1, "wheel changed")
    host = host.replace(old, "    return (p%4==2 || r%2==0)")
    old = "if (all(value==(ulong2)(1,0)))"
    require(kernel.count(old)==1, "residue output changed")
    # With q=2pk+1 < 2^64 the saved reciprocal is -1 precisely when it is q-1.
    kernel = kernel.replace(old,"""ulong minus_one = (ulong)(2*p)*k;
        if (all(value==(ulong2)((uint)minus_one,minus_one>>32)))""")
    return host, kernel


def guarded(command, cwd, lock, text=None):
    require(idle_search.available(),"requires AC power and ten minutes idle")
    start = time.monotonic()
    with subprocess.Popen(["nice","-n","18",*command],cwd=cwd,stdin=subprocess.PIPE,
                          stdout=subprocess.PIPE,stderr=subprocess.STDOUT,
                          pass_fds=(lock.fileno(),),text=True) as proc:
        try:
            while True:
                try:
                    out, _ = proc.communicate(input=text, timeout=0.5)
                    break
                except subprocess.TimeoutExpired:
                    text = None
                    require(time.monotonic()-start<25 and idle_search.available(),
                            "benchmark window ended")
        finally:
            if proc.poll() is None:
                proc.kill()
        require(proc.returncode==0, out[-1500:])
    return out,time.monotonic()-start


def decode(line, name, m):
    pattern = (rf"^{name} p={3*m} paired=0 blocks=(\d+) positions=(\d+) powers=(\d+) "
               r"seconds=(\S+) hits=(\d+)((?: k=\d+)*)$")
    match = re.fullmatch(pattern,line)
    require(match, "invalid result line "+line[:250])
    blocks,positions,powers = map(int, match.groups()[:3])
    hits = sorted(map(int,re.findall(r"k=(\d+)",match[6])))
    require(len(hits)==int(match[5]) and 0<powers<=positions,"wrong hit count")
    require(all(pow(2,3*m,6*m*k+1)==6*m*k for k in hits),"incorrect power")
    return dict(blocks=blocks,positions=positions,powers=powers,
                seconds=float(match[4]),multipliers=hits)


def expected_schedule(m,first,last):
    # Enumerate the independently allowed k classes, then count their terms.
    blocks = positions = 0
    step = 2 if m%4==0 else 1
    for k in range(first+(-first)%step,min(first+wheel,last+1),step):
        if gcd(6*m*k+1,wheel)!=1:
            continue
        size = (last-k)//wheel+1
        blocks += (size+width-1)//width
        positions += size
    return blocks,positions


def analyze(raw, rows, lo, hi):
    lines=iter(raw.splitlines())
    checks = []
    for m,k in known:
        q = 6*m*k+1
        require(factor_test(m,q),"bad positive control")
        data = decode(next(lines),"control",m)
        require(data["multipliers"].count(k)==2, "missed control")
        checks.append(dict(m=m,q=q,**data))
    results=[]
    for row in rows:
        m = row["m"]
        first = ((1<<lo)-2)//(6*m)+1 if lo else 1
        last = ((1<<hi)-2)//(6*m)
        require(next(lines)==f"interval m={m} first={first} last={last}", "range mismatch")
        sample = decode(next(lines),"sample",m)
        band = decode(next(lines),"interval",m)
        require((band["blocks"],band["positions"])==expected_schedule(m,first,last),
                "missing wheel class")
        require(sample["blocks"]==8 and set(sample["multipliers"])<=set(band["multipliers"]),
                "sample mismatch")
        factors = []
        for k in band["multipliers"]:
            q = 6*m*k+1
            require(first<=k<=last and k%row["k_step"]==0, "hit out of bounds")
            # A divisor of 2^(3m)+1 might instead belong to the cancelled
            # factor 2^m+1. Extract its intersection with our exact N.
            x = pow(2,m,q)
            divisor = gcd(q,x*x-x+1)
            if divisor>1:
                require(factor_test(m,divisor) and divisor.bit_length()<m,"incorrect divisor")
                factors.append(divisor)
        results.append(dict(**row,first=first,last=last,sample=sample,band=band,
                            factors=sorted(set(factors))))
    require(next(lines,None) is None,"unparsed output")
    return checks,results


def metadata():
    files=[here/"criterion.py",here/"sieve.py",here/"screen.cpp",
           project/"pm1_complement.cpp",project/"pm1_complement.cl"]
    return {p.name:digest(p) for p in files}


def run(hi):
    require(hi in tiers[1:],"unknown search tier")
    lo = tiers[tiers.index(hi)-1]
    receipt = here/f"through{hi}.json"
    require(not receipt.exists(),"interval already recorded")
    rows = family()
    # Directly verify the published factor before skipping its known multiple.
    known_m, known_k = known[-1]
    q = 6*known_m*known_k+1
    require(q==77309411329 and factor_test(known_m,q),"bad historical divisor")
    split = algebraic_split()
    require(split["factor_digit_upper_bound"]<100_000_000,"large split factor")
    rows = [r for r in rows if r["m"] not in (known_m,split["m"])]
    previous = None
    hashes = metadata()
    if lo:
        path = here/f"through{lo}.json"
        old=json.loads(path.read_bytes())
        require(old["sha256"]==hashes and old["upper_bits"]==lo,"previous run changed")
        rows = [r for r in rows if r["m"] in old["survivors"]]
        previous = digest(path)
    host,kernel = shaders()
    with (idle_search.production/"worker.lock").open("a+") as lock, tempfile.TemporaryDirectory(dir=here) as tmp:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        out=Path(tmp)
        (out/"sieve.h").write_text(host)
        (out/"screen.cl").write_text(kernel)
        guarded(["clang++","-std=c++20","-O3","-I.","-isystem","/opt/homebrew/include",
                 here/"screen.cpp","-L/opt/homebrew/lib","-lgmpxx","-lgmp","-framework","OpenCL",
                 "-o","screen"],out,lock)
        binary = digest(out/"screen")
        text = "".join(f"{r['m']}\n" for r in rows)
        raw,seconds = guarded(["./screen","screen.cl",str(lo),str(hi)],out,lock,text)
        checks,results = analyze(raw,rows,lo,hi)
        small = controls()
    survivors = [r["m"] for r in results if not r["factors"]]
    found = {r["m"]:r["factors"] for r in results if r["factors"]}
    require(metadata()==hashes, "code changed")
    record = dict(lower_bits=lo,upper_bits=hi,wall_seconds=seconds,sha256=hashes,
                  previous_sha256=previous,binary_sha256=binary,small=small,known_controls=checks,
                  known_factor=dict(m=known_m,q=q,url=keller),algebraic=split,trials=results,
                  powers=sum(r["band"]["powers"] for r in results),
                  gmp_checks=sum(r["powers"] for r in checks)+sum(r["sample"]["powers"] for r in results),
                  survivors=survivors,factors=found,raw=raw.splitlines())
    print(hi, len(rows), "trial candidates",len(survivors),"survive",found,
          record["powers"],"powers",record["gmp_checks"],"GMP checks",seconds,"seconds")
    with receipt.open("x") as stream:
        json.dump(record,stream,indent=2)
        stream.write("\n")


if __name__=="__main__":
    run(int(sys.argv[1]))
