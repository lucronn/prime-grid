"""Union of progressions q = 6mk+1, k even, for the 11 remaining C_m."""
from contextlib import contextmanager
import fcntl
from itertools import combinations
import json
from math import gcd, lcm
from pathlib import Path
import re
import sys
import tempfile

here = Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent))
from criterion import factor_test, require
import sieve
from sieve import digest, guarded, idle_search, width

wheel = 32*243
lower, upper = 1<<62, 1<<64
modes = ("original","two_limb","shared")


def candidates():
    import audit
    result = audit.verify_screens()
    old = json.loads((here.parent/"audit.json").read_bytes())
    require(all(old[key]==value for key,value in result.items()),"previous audit differs")
    rows = sorted(result["survivors"],key=lambda r:r["a"])
    require(len(rows)==11 and all(r["a"]>=2 and r["k_step"]==2 and
            r["m"]==2**r["a"]*3**r["b"] for r in rows),"unexpected rows")
    require(all(r["a"]<s["a"] and r["b"]>=s["b"] for r,s in zip(rows,rows[1:])),
            "rows must be ordered by increasing 2-part and decreasing 3-part")
    return rows


def union_size(rows, lo, hi):
    # Independent inclusion-exclusion of the 11 sets q=1 mod 12m.
    def size(group):
        stride = lcm(*(12*r["m"] for r in group))
        return (hi-2)//stride-(lo-2)//stride
    return sum((-1)**(i+1)*size(group) for i in range(1,len(rows)+1)
               for group in combinations(rows,i))


def plan(rows, mode, lo, hi):
    require(mode in modes and lower<=lo<hi<=upper,"invalid experiment")
    jobs = []
    for i,r in enumerate(rows):
        m = r["m"]
        # An earlier row divides q-1 after removing 12 precisely when
        # the missing 3-part divides k. The nearest row suffices.
        exclude = gap = 0
        if mode=="shared":
            if i:
                exclude = 3**(rows[i-1]["b"]-r["b"])
                require(wheel%exclude==0,"unexpected overlap")
            if exclude==1:
                continue
            gap = rows[-1]["a"]-r["a"]
        first = (lo-2)//(6*m)+1
        last = (hi-2)//(6*m)
        jobs.append((m,gap,exclude,first,last))
    return jobs


def count(job, step):
    m,gap,exclude,first,last = job
    positions = blocks = 0
    for k in range(first+first%2,min(first+step,last+1),2):
        if (exclude and k%exclude==0) or gcd(6*m*k+1,step)>1:
            continue
        terms = (last-k)//step+1
        blocks += (terms+width-1)//width
        positions += terms
    return blocks,positions


def exponent(m,gap,k):
    # Independent of the GPU bit operations.
    shift = max(d for d in range(gap+1) if k%32==0 or k%(2<<d)==0)
    return (3*m)<<shift


def controls(mode):
    # Goldilocks places a hit within 2^32 of the register limit.
    checks = [(268435456,0,48,-1),(35652128,0,86234890240,-1)]
    if mode=="shared":
        checks.extend([
            (201326592,2,64,-1),   # Keller's factor transferred from m=2^28
            (201326592,3,64,1),    # One extra square must still be detected
            (169869312,5,4,1),     # Cancelled 2^m+1
            (226492416,3,1432,-1),
            (20532,0,81941468195914,-1),
            (194865564,0,6124606892,1),
            (215127732,0,10006229188,1),
            (35652128,23,86234890240,1)])
    for m,gap,k,sign in checks:
        q = 6*m*k+1
        require(q<upper and pow(2,exponent(m,gap,k),q)==sign%q,"bad positive control")
    return [(m,gap,0,k,k) for m,gap,k,_ in checks]


def sources():
    files = [here/"shared.py",here/"screen.cpp",here/"montgomery.cl",
             here.parent/"audit.py",here.parent/"through62.json"]
    return dict(sieve.metadata(),**{f.name:digest(f) for f in files})


def replace_one(source,old,new):
    require(source.count(old)==1,"expected a single template match for "+old)
    return source.replace(old,new)


def specialize(mode):
    host,kernel = sieve.shaders()
    step = wheel if mode=="shared" else sieve.wheel
    host = replace_one(host,"wheel=4620",f"wheel={step}")
    kernel = replace_one(kernel,"STEP 4620",f"STEP {step}")
    host = replace_one(host,"void audit_block(U p,","W reference_power(U,W,U);\nvoid audit_block(U gap, U p,")
    host = replace_one(host,"base.get_mpz_t(),p,q.","base.get_mpz_t(),reference_power(p,k,gap),q.")
    host = replace_one(host,"struct Run {","struct Run {\n    U max_gap=0;")
    host = replace_one(host,"audit_block(p,paired","audit_block(max_gap,p,paired")
    if mode!="original":
        start = kernel.index("#define MASK")
        end = kernel.index("// Reciprocal")
        kernel = kernel[:start]+(here/"montgomery.cl").read_text()+"\n"+kernel[end:]
        host = replace_one(host,"gpu.arg(4,initial);","gpu.arg(4,W(0));")
    if mode=="shared":
        test = "all(value==(ulong2)((uint)minus_one,minus_one>>32))"
        kernel = replace_one(kernel,test,test+" || all(value==(ulong2)(1,0))")
    return host,kernel


@contextmanager
def device():
    with (idle_search.production/"worker.lock").open("a+") as lock, tempfile.TemporaryDirectory(dir=here) as tmp:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        yield lock,Path(tmp)


def build(mode,lock,out):
    host,kernel = specialize(mode)
    (out/"sieve.h").write_text(host)
    (out/(mode+".cl")).write_text(kernel)
    guarded(["clang++","-std=c++20","-O3","-I.","-isystem","/opt/homebrew/include",
             here/"screen.cpp","-L/opt/homebrew/lib","-lgmpxx","-lgmp","-framework","OpenCL",
             "-o",mode],out,lock)
    return digest(out/mode)


def decode(line, name, job, mode):
    m,gap,exclude,first,last = job
    pattern = (rf"^{name} p={3*m} paired=0 blocks=(\d+) positions=(\d+) powers=(\d+) "
               r"seconds=(\S+) hits=(\d+)((?: k=\d+)*)$")
    match = re.fullmatch(pattern,line)
    require(match,"invalid output "+line[:240])
    blocks,positions,powers = map(int,match.groups()[:3])
    hits = sorted(map(int,re.findall(r"k=(\d+)",match[6])))
    require(len(hits)==int(match[5]) and 0<powers<=positions and float(match[4])>0,"bad counts")
    for k in hits:
        q = 6*m*k+1
        require(k%2==0 and (not exclude or k%exclude) and
                (first<=k<=last or name=="control"),"invalid hit")
        v = pow(2,exponent(m,gap,k),q)
        require(v==q-1 or (mode=="shared" and v==1),"invalid residue")
    return dict(blocks=blocks,positions=positions,powers=powers,seconds=float(match[4]),hits=hits)


def classify(q,rows):
    factors = {}
    for row in rows:
        m = row["m"]
        x = pow(2,m,q)
        f = gcd(x*x-x+1,q)
        if f>1:
            require(factor_test(m,f) and f.bit_length()<m,"invalid divisor")
            factors[str(m)] = f
    return factors


def analyze(lines,rows,mode,lo,hi):
    step = wheel if mode=="shared" else sieve.wheel
    raw = iter(lines)
    samples = powers = positions = 0
    seconds = 0
    hits = []
    for job in controls(mode):
        item = decode(next(raw),"control",job,mode)
        require(item["hits"].count(job[3])==2 and item["blocks"]==2,"missed control")
        samples += item["powers"]
    for job in plan(rows,mode,lo,hi):
        m,gap,exclude,first,last = job
        sample = decode(next(raw),"sample",job,mode)
        band = decode(next(raw),"interval",job,mode)
        require((band["blocks"],band["positions"])==count(job,step),"missing wheel class")
        require(sample["blocks"]==8 and set(sample["hits"])<=set(band["hits"]),"sample mismatch")
        samples += sample["powers"]
        powers += band["powers"]
        positions += band["positions"]
        seconds += band["seconds"]
        for k in band["hits"]:
            q = 6*m*k+1
            require(lo<=q<hi,"out of band")
            owners = [r["m"] for r in rows if (q-1)%(12*r["m"])==0]
            require(m in owners and (mode!="shared" or owners[0]==m),"wrong owner")
            hits.append(dict(m=m,k=k,q=q,exponent=exponent(m,gap,k),factors=classify(q,rows)))
    require(next(raw,None) is None,"extra output")
    if mode=="shared":
        require(positions==union_size(rows,lo,hi),"union size mismatch")
        require(len(hits)==len({h["q"] for h in hits}),"duplicate hit")
    return dict(positions=positions,powers=powers,gmp_checks=samples,seconds=seconds,hits=hits)


def execute(rows,mode,lo,hi,lock,out):
    jobs = controls(mode)+plan(rows,mode,lo,hi)
    text = "".join(" ".join(map(str,job))+"\n" for job in jobs)
    raw,wall = guarded(["./"+mode,mode+".cl"],out,lock,text)
    lines = raw.splitlines()
    result = analyze(lines,rows,mode,lo,hi)
    print(mode,result["powers"],"powers",result["gmp_checks"],"GMP",
          f'{result["seconds"]:.4f}s intervals, {wall:.4f}s driver',result["hits"],flush=True)
    return dict(mode=mode,lo=lo,hi=hi,raw=lines,wall_seconds=wall,**result)
