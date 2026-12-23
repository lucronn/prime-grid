"""Replay the input, plan, known factors, saved registers, and timing receipts."""
import base64
from hashlib import sha256
import json
from math import lcm, prod
from pathlib import Path
import re
import sys
import zlib

from compare import compare, read, HERE
from coverage import coverage, require
from records.audit import records, P

WIDTH = (P + 7)//8
MODEL = HERE.parent / "wide/b75"


def control_digest():
    # At x=2, multiplication by x^j modulo M_p is a rotation by j bits.
    # Expand the seven control factors as signed powers. Reduce exponents mod p.
    jobs = [(500,13),(501,1),(501,13),(502,1),(502,7),(502,13),(503,13)]
    terms = [(0,1)]
    for k, n in jobs:
        terms = [((h+i)%P, s*t) for h,s in terms for i,t in (((30*k)**2,1),(n*n,-1))]
    total = 0
    for sign in (1,-1):
        # Separate 32-bit lanes keep the partial sum sparse during accumulation.
        lanes = {}
        for pos, s in terms:
            if s == sign:
                word, bit = divmod(pos,32)
                lanes[word] = lanes.get(word,0) + (1 << bit)
        total += sign * sum(v << (32*w) for w,v in lanes.items())
    value = total % ((1 << P) - 1)
    return sha256(value.to_bytes(WIDTH,"big")).hexdigest()


def register(name, report):
    info = report["files"][name]
    path = HERE/(name+".bin")
    require(path.stat().st_size == WIDTH, "bad register length")
    chunks = []
    h = sha256()
    with path.open("rb") as f:
        while data := f.read(4 << 20):
            if not chunks:
                require(data[0] < 1 << (P%8), "noncanonical register")
            h.update(data)
            chunks.append(sha256(data).hexdigest())
        f.seek(-8,2)
        low = f.read().hex()
    require(h.hexdigest() == info["sha256"] and low == info["low64"] and chunks == info["pieces"],
            "register differs from export")
    return dict(sha256=h.hexdigest(), low64=low)


def gpu_result(report):
    initial = records()
    require(initial == read(HERE/"records/audit.json"), "different parent")
    seed = read(MODEL/"seed.json")
    power = 2*P*lcm(*range(1,15001))
    require(report["power_sha256"] == sha256(power.to_bytes(2708,"little")).hexdigest()
            and report["prefixes"] == [r["sha256_be"] for r in seed["checks"]], "prefix mismatch")
    test, main = report["trials"]
    require(test["control"] == control_digest(), "unexpected sparse control result")
    for row in (test, main):
        log = row["log"]
        require("Tesla T4" in log and "1:512:9:1K:101" in log and "failed checks 0" in log
                and not any(key in log for key in (" EE ", "resuming", "Danger ROE", "check failed")),
                "unexpected GPU status")
    log = main["log"]
    require("21656 iterations" in log and "L=32" in log, "wrong first stage")
    checked = re.findall(r" OK\s+(\d+) ([0-9a-f]{16}) ", log)
    steps = list(range(1025,21658,1024)) + [21633,21657]
    require([int(k) for k,_ in checked] == steps, "missing Gerbicz checks")
    x = register("x",report)
    acc = register("acc",report)
    require(x["low64"] == checked[-1][1] and f"acc {acc['low64']}, failed checks 0" in log,
            "output words inconsistent with GPU log")
    rows = zlib.decompress(base64.b64decode(report["items"])).decode().splitlines()
    d,m,table,begin,end,pairs = map(int,rows[0].split())
    schedule = coverage(d,m,[tuple(map(int,row.split())) for row in rows[1:]])
    require((table,pairs) == (schedule["table_size"],schedule["pairs"])
            and begin == (15001+d//2)//d and end == (180000+d//2)//d+1, "wrong plan dimensions")
    require(f"Stage 2 B1=15000 B2=180000: D={d} M={m} " in log, "plan and program disagree")
    n_mul = schedule["differences"] + 2*(end-begin)
    require(f"Stage 2 done: {n_mul} multiplications" in log, "stage two truncated")
    one, = re.findall(r"CHECKED ONE ([\d.]+)",log)
    (two, count), = re.findall(r"CHECKED TWO ([\d.]+) (\d+)",log)
    require(int(count) == n_mul and main["elapsed"] > float(one)+float(two), "inconsistent timing")
    return dict(p=P,b1=15000,b2=180000,checked_blocks=len(steps),prefixes=len(seed["checks"]),
                stage_one_seconds=float(one),stage_two_seconds=float(two),n_mul=n_mul,plan=schedule,
                x=x,acc=acc,control_seconds=test["elapsed"],gpu_job_seconds=main["elapsed"])


def price(gpu, gcd_seconds):
    model = read(MODEL/"opportunities.json")
    schedule, = [s for s in model["schedules"] if s["b1"] == gpu["b1"] and s["b2"] == gpu["b2"]]
    job = schedule["jobs"][0]
    require(job["p"] == P, "different input")
    rest = schedule["jobs"][1:]
    one, two = gpu["stage_one_seconds"], gpu["stage_two_seconds"]
    measured = one + two + gcd_seconds
    return dict(projected_gpu=job["seconds"], measured_gpu=one+two, projected_gcd=model["gcd_seconds"],
                measured_gcd=gcd_seconds, serial_seconds=measured, factor_model=job["factor_probability"],
                residual_tf76_chance=1-prod(1-j["factor_probability"] for j in rest if j["tf"]==76),
                residual_all_chance=1-prod(1-j["factor_probability"] for j in rest),
                joint_prime_proxy=job["prime_proxy"], remaining_joint_proxy=sum(j["prime_proxy"] for j in rest),
                factor_hours_if_replicable=measured/(3600*job["factor_probability"]))


def verify():
    report = read(HERE/"report.json")
    gpu = gpu_result(report)
    final = read(HERE/"gcd.json")
    require(final["p"] == P and final["acc"] == gpu["acc"]["sha256"] and final["seconds"] > 0,
            "wrong GCD input")
    f = int(final["gcd"])
    if f != 1:
        require(1 < f and f.bit_length() < P and pow(2,P,f)==1 and
                int.from_bytes((HERE/"acc.bin").read_bytes(),"big") % f == 0, "invalid factor")
    budget = read(HERE/"budget.json")
    record, = budget["history"]
    meter = record["release_meter"]
    require(budget["active"] is None and meter["rate"] == meter["count"] == 0 and not meter["endpoints"]
            and record["peak_rate"] <= 1.32 and record["gpu"] == "T4", "release unverified")
    require(record["archive"] == report["archive"] and record["runner"] == sha256((HERE/"remote.py").read_bytes()).hexdigest(),
            "runner mismatch")
    return dict(gpu=gpu, gcd=final, comparison=compare(), timing=price(gpu,final["seconds"]),
                elapsed_seconds=record["released"]-record["started"], estimated_units=budget["elapsed_estimate"],
                released=True, build_seconds=report["build_seconds"],
                files={name:sha256((HERE/name).read_bytes()).hexdigest()
                       for name in ("report.json","gcd.json","budget.json","driver.cpp","factor.py","coverage.py")})


if __name__ == "__main__":
    require(sys.argv[1:] in ([],["--record"]),"usage: verify.py [--record]")
    data = verify()
    output = HERE/"audit.json"
    if sys.argv[1:]:
        with output.open("x") as f:
            json.dump(data,f,indent=2,allow_nan=False)
            f.write("\n")
    require(data == read(output), "replay differs")
    print(data["gpu"]["plan"],data["gcd"],data["timing"])
