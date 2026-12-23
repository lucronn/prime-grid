"""Price the 123 earlier bounds using one measured T4 run and a Colab CPU GCD."""
from bisect import bisect_right
import json
from math import isclose, isqrt
from pathlib import Path
import subprocess
import sys
import tempfile

from verify import HERE, P, read, require
sys.path.insert(0,str(HERE.parent))
from yield_model import sieve, lcm_to, pm1_model, datadir


def plan(bounds, slots, primes):
    source = HERE.parents[1]/"checked-prpll"
    with tempfile.TemporaryDirectory() as work:
        program = Path(work)/"plans"
        subprocess.run(["clang++","-std=c++20","-Wl,-dead_strip","-I"+str(source/"src"),
                        str(HERE/"plans.cpp"),str(source/"build-metal/Pm1.o"),
                        str(source/"build-metal/Pm1Bounds.o"),"-o",str(program)],check=True)
        data = "".join(f"{P} {lo} {hi} {slots}\n" for lo,hi in sorted(bounds))
        result = subprocess.run([program], input=data, capture_output=True, text=True,check=True)
    plans = {}
    for row in result.stdout.splitlines():
        lo,hi,bits,d,m,table,count,pairs,nmul = map(int,row.split())
        require(count == bisect_right(primes,hi)-bisect_right(primes,lo), "wrong orders")
        if count:
            steps = (hi+d//2)//d + 1 - (lo+1+d//2)//d
            require(nmul == count-pairs + 2*steps and table <= slots, "bad plan")
        # PRPLL Pm1Bounds.cpp: table build, per-entry checks and setup, in product units.
        cost = nmul + 2*((m+1)//2) + 1.1*table + 400 if count else 0
        plans[lo,hi] = dict(bits=bits,d=d,m=m,table=table,nmul=nmul,cost=cost)
    require(set(plans) == bounds, "missing plans")
    return plans


def stage1(bits):
    if bits < 2:
        return 0
    length = max(2,isqrt(bits//20))
    return (bits-1)*(1+2/length)


def evaluate(audit):
    gpu = audit["gpu"]
    initial = (gpu["b1"],gpu["b2"])
    grid = read(HERE.parent/"yields.json")
    n = len(grid["targets"])-1
    require(P == grid["targets"][0] and n == 10 and len(grid["rows"]) == 123,"unexpected grid")
    primes = sieve(max(r["b2"] for r in grid["rows"]))
    bounds = {(r["b1"],r["b2"]) for r in grid["rows"]}
    bounds.update((initial[1],b) for a,b in list(bounds) if a == initial[0] and b > initial[1])
    plans = plan(bounds,gpu["plan"]["table_size"],primes)
    control = plans[initial]
    require(control["nmul"] == gpu["n_mul"] and control["d"] == gpu["plan"]["d"] and
            control["m"] == gpu["plan"]["m"], "planner differs from pilot")
    base = lcm_to(primes,initial[0])
    rate1 = gpu["stage_one_seconds"]/stage1(control["bits"])
    rate2 = gpu["stage_two_seconds"]/control["cost"]
    cpu = audit["gcd"]["seconds"]
    survival = pm1_model(datadir/"pm1prob.c")
    keep = survival(P,76,*initial)
    require(isclose(1-keep,audit["timing"]["factor_model"]), "revised smoothness model")
    fresh, extension = [], []
    for row in grid["rows"]:
        a,b = row["b1"],row["b2"]
        task = plans[a,b]
        survive = survival(P,76,a,b)
        expected = row["expected"]-(1-survive)
        any_factor = 1-(1-row["probability_any"])/survive
        seconds = rate1*stage1(task["bits"]) + rate2*task["cost"]
        serial = n*(seconds+cpu)
        piped = seconds+(n-1)*max(cpu,seconds)+cpu
        fresh.append(dict(b1=a,b2=b,seconds_gpu=seconds,seconds_gcd=cpu,expected=expected,
                          any_factor=any_factor,serial=serial,piped=piped,
                          serial_per_day=86400*expected/serial,piped_per_day=86400*expected/piped))
        if a < initial[0] or b < initial[1] or (a,b) == initial:
            continue
        # After a negative result, an extension with unchanged B1 only adds new
        # orders. Larger B1 reuses x but requires all stage-two terms again.
        smooth = lcm_to(primes,a)
        ratio, remainder = divmod(smooth,base)
        require(remainder == 0, "power not nested")
        extra = plans[initial[1],b] if a == initial[0] else task
        # Favor extending the saved input: charge only one square per new bit,
        # ignoring multiplies by a general base and register upload.
        lower_cost = rate1*max(0,ratio.bit_length()-1) + rate2*extra["cost"] + cpu
        chance = 1-survive/keep
        extension.append(dict(b1=a,b2=b,extra_factor_probability=chance,
                              optimistic_seconds=lower_cost,optimistic_per_day=86400*chance/lower_cost))
    serial = max(fresh,key=lambda r:r["serial_per_day"])
    piped = max(fresh,key=lambda r:r["piped_per_day"])
    extend = max(extension,key=lambda r:r["optimistic_per_day"])
    current, = [r for r in fresh if (r["b1"],r["b2"])==initial]
    require(isclose(current["serial"]/n,audit["timing"]["serial_seconds"]), "wrong pilot calibration")
    return dict(fresh_count=n,bounds=len(fresh),extension_bounds=len(extension),same_bounds=current,
                best_serial=serial,best_pipelined=piped,best_if_extending=extend,
                projected_rate_ratio=piped["piped_per_day"]/current["serial_per_day"],
                extension_vs_best_serial=extend["optimistic_per_day"]/serial["serial_per_day"])


if __name__ == "__main__":
    require(sys.argv[1:] in ([],["--record"]),"usage: schedule.py [--record]")
    audit = read(HERE/"audit.json")
    require(audit["gcd"]["gcd"] == "1","factor takes priority")
    result = evaluate(audit)
    out = HERE/"schedule.json"
    if sys.argv[1:]:
        with out.open("x") as f:
            json.dump(result,f,indent=2,allow_nan=False)
            f.write("\n")
    require(read(out)==result,"schedule changed")
    print(result)
