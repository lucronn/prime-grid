"""Check the first session, the recovered GPU work and the host GCD offline."""
import ctypes
from datetime import datetime
from hashlib import sha256
import json
import math
import platform
import re
import sys
import time

from exercise import HERE,PAIR,OLD,P,REPORT,digest,read,require,exponent_bytes,references,driver
import audit_pair
from audit_pair import boundaries, check_log, check_plan
from yield_model import pm1_model,datadir

RETRY = HERE/"retry"
BACKUP = RETRY/"backup"


def first(row,seed,carry=None):
    p = seed["p"]
    require(p == row["p"] and sha256(exponent_bytes(p)).hexdigest()==row["power_sha256"],
            "wrong first-stage exponent")
    require([r["sha256_be"] for r in seed["checks"]]==row["prefixes"],"prefix mismatch")
    log = row["log"]
    require("Tesla T4" in log and "1:512:9:1K:101" in log and
            not any(bad in log for bad in (" EE ","resuming","check failed","Danger ROE","P-1 loaded")),
            "unexpected device or error")
    elapsed, = re.findall(r"CHECKED ONE ([\d.]+)",log)
    wall = row["elapsed"] if "elapsed" in row else row["end"]-row["start"]
    require(0<float(elapsed)<wall,"invalid timing")
    if carry is None:
        length,steps = boundaries(seed["exponent_bits"])
        require(f"{steps[-1]-1} iterations" in log and f"L={length}" in log,"incorrect native loop")
        checks = re.findall(r" OK\s+(\d+) ([0-9a-f]{16}) ", log)
        require([int(k) for k,_ in checks]==steps and checks[-1][1]==row["low64"], "native comparison")
        require("FOLD OK" not in log,"mixed path")
        return dict(p=p,seconds=float(elapsed),blocks=len(steps),sha256=row["sha256"])
    e = int.from_bytes(exponent_bytes(p),"little")
    radix = 1<<128
    parts = [e >> (i*128) & (radix-1) for i in range(114)]
    h,r = divmod(sum(parts),radix-1)
    q = h+sum(e >> (j*128) for j in range(1,114))
    require(e==q*(radix-1)+r and h==carry, "bad product seed")
    require(f"FOLD OK 14476 128 113 {carry} {row['low64']}" in log and "P-1 stage 1 B1" not in log,
            "missing folded check")
    rounds, = re.findall(r"ROUND ([\d.]+) ([\d.]+)",log)
    require(max(map(float,rounds))<=.4,"roundoff")
    queued = [int(i) for i in re.findall(r"QUEUED (\d+)",log)]
    require(queued==list(range(2060,14477,2048)), "missing block updates")
    width_key = "matched_bytes" if p == OLD else "hashed_bytes"
    require(row[width_key] == seed["bytes_per_residue"] == (p+7)//8,"wrong width")
    out = dict(p=p,seconds=float(elapsed),blocks=1,sha256=row["sha256"],
               carry=h,roundoff=list(map(float,rounds)))
    out[width_key] = row[width_key]
    return out


def gpu_report(original_run,report,refs):
    original,fresh = refs["seeds"]
    old = first(original_run["replay"],original,refs["carries"][str(OLD)])
    require(old["sha256"] == refs["hash"],"old register differs")
    native = first(original_run["native"],fresh)
    require(original_run["running"]==f"{P} stage 2" and not original_run["trials"],
            "unexpected first run")
    # The first run retained only whole-second timestamps around the new
    # method. Include a second for truncation and all intervening overhead.
    last, = re.findall(r"(\d{8} \d\d:\d\d:\d\d)  OK\s+14476 ",original_run["native"]["log"])
    start2, = re.findall(r"(\d{8} \d\d:\d\d:\d\d)  Stage 2 FFT ",original_run["progress"])
    end,begin = (datetime.strptime(t,"%Y%m%d %H:%M:%S") for t in (start2,last))
    upper = (end-begin).total_seconds()+1
    require(0 < upper < native["seconds"],"check the first-session time range")
    row, = report["trials"]
    folded = first(row,fresh,refs["carries"][str(P)])
    check_log(original_run["control"]["log"])
    check_log(report["control"]["log"])
    check_log(row["log"])
    earlier = read(PAIR/"audit.json")
    require(earlier["hashes"]["report.json"]==digest(PAIR/"report.json") and
            report["control"]["hash"]==original_run["control"]["hash"]==
            read(PAIR/"report.json")["control"]["hash"],"control mismatch")
    # A parallel download saved the complete accumulator before the transfer
    # deadline. Only the remote full-width digests survived for x.
    require(report==read(BACKUP/"report.json"),"reports differ across channels")
    audit_pair.HERE = BACKUP
    acc = audit_pair.register(row,"acc")
    x = row["files"]["x"]
    require(len(x["pieces"])==math.ceil(folded["hashed_bytes"]/(4<<20)) and
            all(re.fullmatch("[0-9a-f]{64}",s) for s in x["pieces"]),"missing x chunk digests")
    require(native["sha256"]==folded["sha256"]==x["sha256"]==report["first"]["sha256"]
            and original_run["native"]["low64"]==x["low64"]==row["low64"], "fresh register differs")
    require(row["log"].startswith(report["first"]["log"]) and "CHECKED ONE" in report["first"]["log"],
            "missing early timing")
    plan = check_plan(row)
    (seconds, muls), = re.findall(r"CHECKED TWO ([\d.]+) (\d+)",row["log"])
    require(int(muls)==plan["n_mul"] and 0<float(seconds)<row["end"]-row["start"]-folded["seconds"]
            and f"acc {acc['low64']}, failed checks 0" in row["log"],"stage-two result")
    return dict(replay=old,prior_seconds=earlier["jobs"][0]["stage1"],native=native,folded=folded,
                first_session_upper_seconds=upper,
                stage2=float(seconds),plan=plan,acc=acc,x=x)


def odds():
    parents = read(PAIR.parent/"yields.json")["targets"]
    require(parents[3]==P and len(parents)==11,"wrong target list")
    survive = pm1_model(datadir/"pm1prob.c")
    survival = [survive(p,76,10000,160000) for p in parents[3:]]
    require(math.isclose(1-math.prod(survival), read(PAIR/"audit.json")["model"]["remaining_any_factor"]),
            "probability drift")
    return dict(chance_of_divisor=1-survival[0],other_fresh=len(survival)-1,
                chance_any_other_divisor=1-math.prod(survival[1:]))


def batch_times(count,ratio):
    """Apply just the measured first-stage time ratio to each prior timing scenario."""
    first,second = read(PAIR/"audit.json")["jobs"]
    previous = read(PAIR/"mix.json")
    require(count+1==len(previous["targets"]) and previous["targets"][0]==P,
            "changed batch size")
    scenarios = {}
    for name,job,cpu in [("isolated",first,second["gcd_wall"]),("concurrent",second,first["gcd_wall"])]:
        # With equal jobs, the slower device sets the interval after job one.
        def minutes(gpu_seconds):
            return (gpu_seconds+cpu+(count-1)*max(gpu_seconds,cpu))/60
        old = job["gpu_wall"]
        new = old-job["stage1"]*(1-ratio)
        prior = previous[name]["active_bounds"]
        require(math.isclose(60*minutes(old)+max(old,cpu),prior["seconds"]),"batch calibration")
        scenarios[name] = dict(native_minutes=minutes(old),folded_minutes=minutes(new))
    return scenarios


def receipt(folder,report,work):
    budget = read(folder/"budget.json")
    session, = budget["history"]
    meter = session["release_meter"]
    require(budget["active"] is None and meter["count"]==meter["rate"]==0 and not meter["endpoints"]
            and session["gpu"]=="T4" and session["peak_rate"]<=1.32,"allocation still open")
    require(session["runner"]==digest(folder/"remote.py") and session["archive"]==report["archive"],
            "wrong package")
    elapsed = session["released"]-session["started"]
    require(work+report["build_seconds"]+report["control"]["elapsed"] <= elapsed
            and math.isclose(budget["elapsed_estimate"],elapsed*1.32/3600),"timing receipt")
    return dict(seconds=elapsed,estimated=budget["elapsed_estimate"],metered=budget["metered"])


def local_gcd(path):
    from factor import controls, gcd
    lib = controls()
    raw = path.read_bytes()
    require(len(raw)==(P+7)//8 and 0<int.from_bytes(raw,"big")<(1<<P)-1,"invalid product")
    start = time.monotonic()
    cpu = time.thread_time()
    number = gcd(lib,raw,P)
    return dict(p=P,factor=hex(number),seconds=time.monotonic()-start,cpu=time.thread_time()-cpu,
                acc=sha256(raw).hexdigest(),system=platform.system(),
                gmp=ctypes.c_char_p.in_dll(lib,"__gmp_version").value.decode())


def confirm(record):
    original = read(REPORT)
    report = read(RETRY/"report.json")
    require(report.get("done") and "error" not in report,"incomplete run")
    gpu = gpu_report(original,report,references())
    trial, = report["trials"]
    sessions = [receipt(HERE,original,original["replay"]["elapsed"]+original["native"]["elapsed"]),
                receipt(RETRY,report,trial["end"]-trial["start"])]
    units = sum(item["estimated"] for item in sessions)
    metered = sum(item["metered"] for item in sessions)
    require(max(units,metered) <= .44,"session budget")
    path = RETRY/"gcd.json"
    acc = BACKUP/f"{P}-acc.bin"
    if record and not path.exists():
        print("Stage-one digest, stage-two bytes and release receipts verified. Running one host GCD.",flush=True)
        result = local_gcd(acc)
        with path.open("x") as f:
            json.dump(result,f,indent=2)
            f.write("\n")
    g = read(path)
    require(g["p"]==P and g["acc"]==gpu["acc"]["sha256"],"GCD mismatch")
    factor = int(g["factor"],16)
    require(0<factor and factor.bit_length()<P,"invalid gcd")
    if factor>1:
        require(pow(2,P,factor)==1 and int.from_bytes(acc.read_bytes(),"big")%factor==0,
                "invalid divisor")
    cost = g["seconds"]
    require(0<g["cpu"]<=cost*1.01, "unreasonable GCD time")
    old = gpu["native"]["seconds"]
    new = gpu["folded"]["seconds"]
    rest = gpu["stage2"]+cost
    comparisons = dict(stage1_seconds_saved=old-new,stage1_fraction_saved=1-new/old,
                       same_session_min_saving=1-gpu["first_session_upper_seconds"]/old,
                       stage1_speed_ratio=old/new,stage1_vs_earlier=1-gpu["replay"]["seconds"]/gpu["prior_seconds"],
                       native_serial=old+rest,folded_serial=new+rest,serial_fraction_saved=(old-new)/(old+rest))
    model = odds()
    model["other_batch"] = batch_times(model["other_fresh"],new/old)
    return dict(gpu=gpu,gcd=g,seconds_gcd=cost,comparison=comparisons,model=model,
                sessions=sessions,released=True,estimated_units=units,metered_units=metered,
                driver=sha256(driver().encode()).hexdigest(),
                hashes={name:digest(HERE/name) for name in ("report.json","budget.json","reference_seed.json",
                        "preflight.json","exercise.py","remote.py","public/record.json","retry.py",
                        "retry/remote.py","retry/budget.json","retry/gcd.json","retry/report.json",
                        "retry/backup/report.json")})


if __name__=="__main__":
    require(sys.argv[1:] in ([],["--record"]),"usage: confirm.py [--record]")
    data = confirm(bool(sys.argv[1:]))
    path = HERE/"result.json"
    if sys.argv[1:]:
        with path.open("x") as f:
            json.dump(data,f,indent=2,allow_nan=False)
            f.write("\n")
    require(data==read(path),"result changed")
    print(data["gcd"]["factor"],data["comparison"],data["seconds_gcd"],data["model"])
