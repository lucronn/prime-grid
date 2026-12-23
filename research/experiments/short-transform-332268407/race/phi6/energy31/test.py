"""Check the narrower CRT bound and repeat a full-size comparison in both orders."""
import fcntl
import json
from math import isqrt, prod
from pathlib import Path
import re
from statistics import mean
import sys
from tempfile import TemporaryDirectory

from build import base, build, fields, here, sources
from criterion import require
from sieve import digest, guarded, idle_search
import validate

order = ["original","energy","energy","original"]
record = here/"results.json"
length = 4718592
limit = 560000000


def bounds():
    # Let z_i=x_i+y_i W and W=exp(i*pi/3). |W|=1, so even after
    # wrapping, the magnitude of any coefficient is at most
    # sum |z_i| |z_{k-i}| <= sum |z_i|^2 by Cauchy-Schwarz.
    # Each coordinate in this basis is bounded by 2/sqrt(3) times
    # the magnitude. 2|z_i|^2 = x_i^2+y_i^2+(x_i+y_i)^2.
    p = prod(q for q,_,_ in fields)
    R = 1<<32
    D = (1<<35)+(1<<24)
    require(all(32*q>D and 2*q<R for q,_,_ in fields),"digit offset or butterfly")
    worst = length*(2*((D+R-1)//R)**2+((2*D+R-1)//R)**2)
    strict = isqrt(3*p*p-1)//R**2
    require(worst==451*length<R and limit<=strict,"overflow or ambiguous lift")
    radix = 1<<36
    first = (p-1+radix//2)//radix
    second = (2*first+radix)//radix
    require(radix//2+2*second<=D and 2*first+radix<1<<63,"carry overflow")
    # At both extremes of the dense control the centered representative
    # is wrong, and the parity lift must select its opposite sign.
    require(p<6*(length-1)*(1<<68)<6*length*(1<<68)<2*p,"weak edge control")
    require(96*length<limit<worst,"bad controls")
    return dict(product=p,strict_charge_limit=strict,used_limit=limit,maximum_charge=worst,
                first_carry=first,second_carry=second,output_limit=radix//2+2*second)


def parse(lines):
    require(lines[0]=="DEVICE Apple M4","unexpected GPU")
    steps,charges,states = [],[],{}
    for line in lines[1:]:
        t = line.split()
        if t[0]=="STEPS":
            _,i,n,gpu,wall,flag = t
            require(0<float(gpu)<=float(wall)+0.02,"invalid timing")
            steps.append((int(i),int(n),int(flag)))
        if t[0]=="ENERGY":
            charges.append(tuple(map(int,t[1:])))
        if t[0]=="STATE":
            require(re.fullmatch("[0-9a-f]{64}",t[2]) and t[1] not in states,"bad digest")
            states[t[1]]=t[2]
    return steps,charges,states


def controls(lines):
    steps,charges,states = parse(lines)
    require(steps==[(0,1,0),(1,8,0),(0,1,4)] and not states,"expected range rejection")
    require([line for line in lines if line.startswith("PASS field ")]==
            [f"PASS field {q} 4096" for q,_,_ in fields],"missing field arithmetic")
    require([int(line.split()[2]) for line in lines if re.fullmatch(
            r"PASS GMP \d+ \d+ [0-9a-f]{64}",line)]==[1,9],"missing dense GMP checks")
    require("PASS parity fault" in lines and lines[-1]=="PASS energy fault","fault detection")
    require(charges[0]==(0,96*length) and charges[-1]==(0,451*length) and
            [i for i,c in charges[:-1] if 0<c<=limit]==list(range(9)),"wrong dense charge")


def audit(data):
    require(sources()==data["sources"],"source changed")
    chain = json.loads((base/"chain.json").read_bytes())
    require(all(digest(base/f)==h for f,h in chain["sha256"].items()),"changed reference")
    prefix = validate.decode("\n".join(chain["raw"]))["checks"]
    controls(data["controls"])
    require([r["mode"] for r in data["runs"]]==order,"wrong order")
    expected = [(0,8,0),(8,8,0),(16,8,0),(24,2,0),(26,1,0),(27,1,0)]
    expected += [(i,8,0) for i in range(28,92,8)]
    endpoints = set()
    measured = {"original":[],"energy":[]}
    traces = []
    for run in data["runs"]:
        mode = run["mode"]
        raw = run["raw"]
        steps,charges,states = parse(raw)
        require(steps==expected and list(states)==["26","27","28","92"],"incomplete run")
        require(all(states[k]==v["big_endian_sha256"] for k,v in prefix.items()),"GMP mismatch")
        if mode=="energy":
            require([i for i,c in charges if 0<c<=limit]==list(range(92)) and charges[0]==(0,2),
                    "coefficient out of range")
            traces.append([c for i,c in charges])
        else:
            require(not charges,"wrong driver")
        endpoints.add(states["92"])
        timed, = [float(line.split()[2]) for line in raw if line.startswith("TIMED 64 ")]
        require(0<timed<1000 and 64*timed/1000<run["wall_seconds"],"invalid total")
        measured[mode].append(timed)
    require(traces[0]==traces[1] and len(endpoints)==1,"replay mismatch")
    times = {k:mean(v) for k,v in measured.items()}
    ratio = times["original"]/times["energy"]
    days = {k:t*(2*length*36-1)/86400000 for k,t in times.items()}
    return dict(bounds=bounds(),rounds_ms=measured,mean_ms=times,throughput_ratio=ratio,
                time_saved=1-1/ratio,projected_days=days,peak_charge=max(traces[0]),
                endpoint_sha256=endpoints.pop(),first_step=28,last_step=92)


def measure():
    require(not record.exists(),"comparison already recorded")
    data = dict(sources=sources(),runs=[])
    with (idle_search.production/"worker.lock").open("a+") as lock, TemporaryDirectory(dir=here) as tmp:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        out = Path(tmp)
        data["binaries"] = {mode:build(mode,out,lock) for mode in order[:2]}
        raw,_ = guarded(["./check","controls"],out/"energy",lock)
        data["controls"] = raw.splitlines()
        controls(data["controls"])
        for mode in order:
            raw,wall = guarded(["./check"],out/mode,lock)
            lines = raw.splitlines()
            print(mode,lines[-2:],flush=True)
            data["runs"].append(dict(mode=mode,raw=lines,wall_seconds=wall))
    data["summary"] = audit(data)
    with record.open("x") as f:
        json.dump(data,f,indent=2)
        f.write("\n")
    return data


if __name__=="__main__":
    require(sys.argv[1:] in ([],["--run"]),"expected --run or no arguments")
    if sys.argv[1:]:
        bounds()
        result = measure()
    else:
        result = json.loads(record.read_bytes())
        require(result["summary"]==audit(result),"comparison mismatch")
    print(json.dumps(result["summary"],indent=2))
