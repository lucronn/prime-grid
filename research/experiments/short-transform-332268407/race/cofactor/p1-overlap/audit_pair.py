"""Check the two complete GPU schedules, GMP inputs and overlapping wall times."""
import base64
from hashlib import sha256
import json
import math
from pathlib import Path
import re
import sys
import zlib

from run_pair import HERE, PILOT, INPUTS, B1, B2, DURATION, digest, exponent_bytes, inputs
from plancheck import coverage, require
from yield_model import datadir, pm1_model


def read(path):
    return json.loads(path.read_bytes())


def register(row, name):
    p = row["p"]
    width = (p+7)//8
    path = HERE/f"{p}-{name}.bin"
    info = row["files"][name]
    require(path.stat().st_size==width, "truncated export")
    h = sha256()
    chunks = []
    with path.open("rb") as f:
        while part := f.read(4 << 20):
            if not chunks:
                require(part[0] < 1 << (p%8), "register exceeds modulus width")
            chunks.append(sha256(part).hexdigest())
            h.update(part)
        f.seek(-8,2)
        tail = f.read().hex()
    require(info == dict(sha256=h.hexdigest(),pieces=chunks,low64=tail), "wrong register")
    return dict(sha256=h.hexdigest(),low64=tail)


def boundaries(bits):
    length = math.isqrt(bits//20)
    k = 1
    steps = []
    while k < bits:
        left = bits-k
        if left >= length:
            k += length*min(length,left//length)
        else:
            k += left
        steps.append(k)
    return length,steps


def check_plan(row):
    log = row["log"]
    raw = zlib.decompress(base64.b64decode(row["items"])).decode().splitlines()
    d,m,table,lo,hi,pairs = map(int,raw[0].split())
    require((lo,hi)==((B1+1+d//2)//d,(B2+d//2)//d+1), "wrong k range")
    items = [tuple(map(int,r.split())) for r in raw[1:]]
    detail = coverage(d,m,items)
    require((table,pairs)==(detail["table_size"],detail["pairs"]), "plan counts changed")
    require(f"Stage 2 B1={B1} B2={B2}: D={d} M={m} " in log and
            f"Stage 2 table of {table} built and checked" in log, "unverified schedule")
    n_mul = len(items)+2*(hi-lo)
    require(f"Stage 2 done: {n_mul} multiplications" in log,"wrong stage-two length")
    return dict(**detail,n_mul=n_mul)


def check_log(log):
    require("Tesla T4" in log and "1:512:9:1K:101" in log and "failed checks 0" in log,
            "unexpected device or errors")
    require(not any(s in log for s in (" EE ","resuming","Danger ROE","check failed","P-1 loaded")),
            "unexpected resume or failed check")


def check_job(seed,row,g):
    p = seed["p"]
    require(row["p"] == g["p"] == p and row["start"] < row["end"] <= g["start"] < g["end"],
            "job identity or timestamps")
    require(row["power_sha256"] == sha256(exponent_bytes(p)).hexdigest() and
            row["prefixes"] == [x["sha256_be"] for x in seed["checks"]], "wrong starting values")
    x = register(row,"x")
    acc = register(row,"acc")
    log = row["log"]
    check_log(log)
    length,steps = boundaries(seed["exponent_bits"])
    require(f"{steps[-1]-1} iterations" in log and f"L={length}" in log,"wrong stage one")
    checks = re.findall(r" OK\s+(\d+) ([0-9a-f]{16}) ", log)
    require([int(k) for k,_ in checks]==steps and checks[-1][1]==x["low64"], "missing first-stage check")
    require(f"acc {acc['low64']}, failed checks 0" in log, "accumulator word")
    plan = check_plan(row)
    one, = re.findall(r"CHECKED ONE ([\d.]+)",log)
    (two,muls), = re.findall(r"CHECKED TWO ([\d.]+) (\d+)",log)
    require(int(muls)==plan["n_mul"] and 0 < float(one)+float(two) < row["end"]-row["start"],
            "job timing or product count")
    f = int(g["factor"],16)
    require(g["acc"]==acc["sha256"] and 0 < g["cpu"] <= 1.01*(g["end"]-g["start"]), "GMP receipt")
    require(0 < f and f.bit_length()<p,"invalid GCD")
    if f > 1:
        require(pow(2,p,f)==1 and int.from_bytes((HERE/f"{p}-acc.bin").read_bytes(),"big") % f == 0,
                "invalid divisor")
    return dict(p=p,word=seed["prp_word"],stage1=float(one),stage2=float(two),checks=len(checks),plan=plan,
                gpu_wall=row["end"]-row["start"],gcd_wall=g["end"]-g["start"],gcd_cpu=g["cpu"],
                gcd=g["factor"],gmp=g["gmp"],x=x,acc=acc)


def timing(report,jobs):
    first,second = report["trials"]
    a,b = report["gcd"]
    require(first["end"] <= second["start"] and a["end"] <= b["start"], "worker ordering")
    overlap = max(0,min(second["end"],a["end"])-max(second["start"],a["start"]))
    window = b["end"]-first["start"]
    summed = sum(r["gpu_wall"]+r["gcd_wall"] for r in jobs)
    gap = window - (summed-overlap)
    require(gap >= -1e-5 and 0 < window <= summed+gap, "invalid coverage")
    # The first GPU run precedes any GCD, and the last GCD follows both GPU runs.
    # Use these as isolated timing proxies for two similar inputs.
    standalone = jobs[0]["gpu_wall"] + jobs[1]["gcd_wall"]
    serial = 2*standalone
    return dict(wall=window,overlap=overlap,sum_worker_seconds=summed,uncovered=gap,
                serial_proxy=serial,estimated_saved=1-window/serial,
                gpu_wall_ratio=jobs[1]["gpu_wall"]/jobs[0]["gpu_wall"],
                gcd_wall_ratio=jobs[0]["gcd_wall"]/jobs[1]["gcd_wall"],
                projected_pair=2*read(PILOT/"schedule.json")["best_pipelined"]["seconds_gpu"]+
                read(PILOT/"schedule.json")["best_pipelined"]["seconds_gcd"])


def probabilities():
    previous = read(PILOT/"audit.json")
    require(previous["gcd"]["gcd"]=="1", "check earlier parent")
    target = read(HERE.parent/"yields.json")["targets"]
    require(target[:3] == [previous["gpu"]["p"],*INPUTS] and len(target)==11, "different inventory")
    model = datadir/"pm1prob.c"
    require(digest(model)==read(datadir/"effort-ranking.json")["pm1_source_sha256"],"different table")
    survive = pm1_model(model)
    chances = [1-survive(p,76,B1,B2) for p in target[1:]]
    require(math.isclose(1-math.prod(1-q for q in chances),
                         read(PILOT/"schedule.json")["best_pipelined"]["any_factor"]),"wrong odds")
    return dict(pair_any_factor=1-math.prod(1-q for q in chances[:2]),
                remaining_any_factor=1-math.prod(1-q for q in chances[2:]),remaining=len(target)-3)


def audit():
    seeds = inputs()
    report = read(HERE/"report.json")
    require(report["done"] and "error" not in report,"unfinished")
    prior = read(PILOT/"audit.json")
    require(digest(PILOT/"report.json")==prior["files"]["report.json"],"changed control")
    require(report["control"]["hash"] == read(PILOT/"report.json")["trials"][0]["control"], "control mismatch")
    check_log(report["control"]["log"])
    jobs = [check_job(*job) for job in zip(seeds,report["trials"],report["gcd"],strict=True)]
    times = timing(report,jobs)
    ledger = read(HERE/"budget.json")
    record, = ledger["history"]
    meter = record["release_meter"]
    require(ledger["active"] is None and meter["rate"] == meter["count"] == 0 and not meter["endpoints"]
            and record["peak_rate"] <= 1.32 and record["gpu"]=="T4", "release unverified")
    require(record["archive"]==report["archive"] and record["runner"]==digest(HERE/"remote.py"),
            "run identity")
    elapsed = record["released"]-record["started"]
    require(record["deadline"]-record["started"]==DURATION and
            elapsed >= times["wall"]+report["build_seconds"]+report["control"]["elapsed"],"timing conflict")
    return dict(bounds=[B1,B2], jobs=jobs, timings=times, model=probabilities(),
                build=report["build_seconds"],control=report["control"]["elapsed"],elapsed=elapsed,
                estimated_units=ledger["elapsed_estimate"], released=True,
                hashes={name:digest(HERE/name) for name in ("run_pair.py","remote.py","plancheck.py",
                    "seed.json","records/audit.json","report.json","budget.json")})


if __name__=="__main__":
    require(sys.argv[1:] in ([],["--record"]),"usage: audit_pair.py [--record]")
    result = audit()
    path = HERE/"audit.json"
    if sys.argv[1:]:
        with path.open("x") as out:
            json.dump(result,out,indent=2,allow_nan=False)
            out.write("\n")
    require(result==read(path),"audit drift")
    print([(j["p"],j["gcd"]) for j in result["jobs"]],result["timings"],result["model"])
