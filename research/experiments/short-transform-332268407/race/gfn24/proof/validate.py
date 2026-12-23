"""Build the scalar GFN transform in an isolated directory and audit all recorded outputs."""
from decimal import Decimal, localcontext
import fcntl
import json
from pathlib import Path
import re
from statistics import mean
import sys
from tempfile import TemporaryDirectory

here = Path(__file__).resolve().parent
base = here.parent
phi = base.parent/"phi6"
sys.path[:0] = [str(base),str(phi)]
import screen
from family import digits, require, L
from sieve import digest, guarded, idle_search

B = 7<<17
fields = (2113929217,2013265921)
roots = (1971140334,1967256669)
record = here/"results.json"
modes = ("stress","oracle","forward","reverse")


def math_checks():
    _,survivors,bands,last = screen.history()
    require(B in survivors and len(bands)==10 and digits(B)==100035962,"candidate changed")
    require(B%3 and B==(7<<17) and 7<1<<17,"Proth precondition")
    for q,r in zip(fields,roots):
        require(q%(2*L)==1 and pow(r,L,q)==q-1,"wrong transform order")
    p = fields[0]*fields[1]
    require((21*fields[1])%fields[0]==1,"bad CRT inverse")
    maximum = L*(B//2+25)**2
    high = maximum//(B*B)
    total = 3*(2*(B-1)+high)
    correction = (total+B//2)//B
    require(maximum==3531206947413950464 and maximum<p<2**63 and
            total<2**31 and correction<=25,"carry or CRT overflow")
    with localcontext() as ctx:
        ctx.prec=96
        odd_log = L*Decimal(7).ln()/Decimal(2).ln()
        mixed = int(odd_log)
        fraction = 2**(odd_log-mixed)
        prefix = int(fraction*2**27)
        next_bits = int(fraction*2**91) & ((1<<64)-1)
        require((int(fraction*2**91)>>64)==prefix==253256417,"independent prefix differs")
    pure = 17*L-1
    require(mixed==47099599 and mixed+pure==332312270,"bad step count")
    return dict(B=B,length=L,digits=digits(B),through_56_sha256=last,product=p,
                coefficient_limit=maximum,correction=correction,first_27_exponent=prefix,
                prefix_steps=mixed,pure_steps=pure,triples_next64=next_bits.bit_count())


def sources():
    paths = [here/name for name in ("measure.mm","transform.metal","carry.metal","validate.py")]
    paths += [phi/"measure.mm",phi/"sieve.py",base/"family.py",base/"screen.py"]
    return {str(p.relative_to(base.parent)):digest(p) for p in paths}


def build(out,lock):
    # Reuse Metal device creation, error handling and command submission.
    source = (phi/"measure.mm").read_text()
    header = source[:source.index("constexpr u32 L =")].replace('#include "values.h"',"")
    header += "constexpr u32 L=1u<<24;\nconstexpr u64 R=1ull<<32;\n"
    header += source[source.index("void check("):source.index("struct Pair {")]
    header += source[source.index("struct Host {"):source.index("void fieldTest(")]
    require(header.count('@"field.metal", ')==1,"host template differs")
    (out/"host.h").write_text(header.replace('@"field.metal", ',"")+"}\n")
    guarded(["clang++","-O3","-std=c++20","-fobjc-arc","-I.","-isystem","/opt/homebrew/include",
             here/"measure.mm","-L/opt/homebrew/lib","-lgmpxx","-lgmp","-framework","Metal",
             "-framework","Foundation","-o","measure"],out,lock)
    return digest(out/"measure")


def analyze(data):
    require(data["sources"]==sources(),"source changed")
    info = math_checks()
    logs = {k:v["raw"] for k,v in data["runs"].items()}
    require(list(logs)==list(modes) and all(lines[0]=="DEVICE Apple M4" for lines in logs.values()),
            "missing mode or device")
    require(logs["stress"][1:]==["PASS dense 1 16777216","PASS dense 3 16777216",
                                 "PASS parity injection"],"stress controls failed")
    oracle = logs["oracle"]
    require(len(oracle)==3 and re.fullmatch(r"PASS GMP 27 253256417 \d+",oracle[1]) and
            re.fullmatch(r"DIGITS27 [0-9a-f]{64}",oracle[2]),"missing reference")
    times = dict(prefix=[],pure=[])
    hashes = {}
    for mode in modes[2:]:
        lines = logs[mode]
        require(len(lines)==6 and lines[1]==oracle[2],"incorrect starting state")
        types = list(times) if mode=="forward" else list(reversed(times))
        for k,j in zip(types,(2,4)):
            label,kind,count,ms = lines[j].split()
            require(label=="BENCH" and kind==k and 0<float(ms)<500 and
                    int(count)==(0 if k=="pure" else info["triples_next64"]),"bad timing")
            times[k].append(float(ms))
            name,h = lines[j+1].split()
            require(name==("PURE64" if k=="pure" else "DIGITS91") and
                    re.fullmatch("[0-9a-f]{64}",h) and hashes.setdefault(name,h)==h,"replay differs")
    require(hashes["PURE64"]!=hashes["DIGITS91"],"missing conditional multiply")
    averages = {k:mean(v) for k,v in times.items()}
    days = sum(averages[k]*info[k+"_steps"] for k in averages)/86400000
    return dict(**info,rounds_ms=times,mean_ms=averages,projection_days=days,
                confirmed_prefix_digits_sha256=oracle[2].split()[1],replay_hashes=hashes)


def run():
    require(not record.exists(),"already measured")
    math_checks()
    data = dict(sources=sources(),runs={})
    with (idle_search.production/"worker.lock").open("a+") as lock, TemporaryDirectory(dir=here) as tmp:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        out = Path(tmp)
        data["binary"] = build(out,lock)
        for mode in modes:
            output,elapsed = guarded([out/"measure",mode],here,lock)
            print(mode,round(elapsed,3),output,flush=True)
            data["runs"][mode] = dict(raw=output.splitlines(),wall_seconds=elapsed)
    data["summary"] = analyze(data)
    with record.open("x") as stream:
        json.dump(data,stream,indent=2)
        stream.write("\n")
    return data


if __name__=="__main__":
    require(sys.argv[1:] in ([],["--run"]),"expected --run or no arguments")
    if sys.argv[1:]:
        data = run()
    else:
        data = json.loads(record.read_bytes())
        require(analyze(data)==data["summary"],"record mismatch")
    print(json.dumps(data["summary"],indent=2))
