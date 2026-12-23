"""Bound the value of mixing the 123 P-1 schedules on eight fresh inputs."""
import itertools
import json
import math
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
PILOT = HERE.parent/"p1-pilot"
# Load the same host planner and probability integrator as the original forecast.
sys.path.insert(0,str(PILOT))
from schedule import plan, read, require, pm1_model, datadir, sieve, stage1

PAIR = (10000,160000)


def grid():
    model = read(HERE.parent/"yields.json")
    targets = model["targets"][3:]
    require(model["targets"][:3]==[340120457,340124137,340125937] and len(targets)==8,"wrong inventory")
    bounds = sorted((r["b1"],r["b2"]) for r in model["rows"])
    require(len(set(bounds))==len(bounds)==123,"wrong bounds")
    survive = pm1_model(datadir/"pm1prob.c")
    probs = {b:[1-survive(p,76,*b) for p in targets] for b in bounds}
    return targets,bounds,probs


def price(job, bounds):
    primes = sieve(max(b for a,b in bounds))
    plans = plan(set(bounds), job["plan"]["table_size"],primes)
    control = plans[PAIR]
    require(control["nmul"] == job["plan"]["n_mul"], "wrong production schedule")
    step = job["stage1"]/stage1(control["bits"])
    mul = job["stage2"]/control["cost"]
    overhead = job["gpu_wall"]-job["stage1"]-job["stage2"]
    costs = {b:overhead+step*stage1(s["bits"])+mul*s["cost"] for b,s in plans.items()}
    require(math.isclose(costs[PAIR],job["gpu_wall"]),"missed GPU calibration")
    return costs


def wall(work,cpu):
    # Johnson's order here is increasing GPU cost, since the second operation
    # has a common duration. The two possible bottlenecks occur at either end.
    finish = ready = 0.0
    for run in sorted(work):
        ready += run
        finish = max(finish,ready)+cpu
    require(math.isclose(finish,max(min(work)+len(work)*cpu,sum(work)+cpu)), "timing formula")
    return finish


def relaxation(times, probs, cpu, n):
    # Fix a cheapest job and use its probability upper envelope. Fractional
    # frequencies of all other bounds live on a simplex. On either side of
    # mean(other GPU times) == cpu, the rate is linear-fractional. Its maximum
    # occurs at a pure choice or an edge crossing the separating plane.
    choices = sorted(times,key=times.get)
    best = 0.0
    pick = None
    top = {b:max(probs[b]) for b in choices}
    for i,first in enumerate(choices):
        rest = choices[i:]
        fixed = times[first]+cpu
        for single in rest:
            rate = (top[first]+(n-1)*top[single])/(fixed+(n-1)*max(times[single],cpu))
            if rate>best:
                best,pick = rate,(first,single,single,1.0)
        below = [a for a in rest if times[a]<cpu]
        above = [a for a in rest if times[a]>cpu]
        for a,b in itertools.product(below,above):
            weight = (times[b]-cpu)/(times[b]-times[a])
            mean = weight*top[a]+(1-weight)*top[b]
            rate = (top[first]+(n-1)*mean)/(fixed+(n-1)*cpu)
            if rate>best:
                best,pick = rate,(first,a,b,weight)
    return best,pick


def compare(times, probs, cpu):
    n = len(probs[PAIR])
    def candidate(bounds):
        require(len(bounds)==n,"wrong batch size")
        seconds = wall([times[b] for b in bounds],cpu)
        values = [probs[b][i] for i,b in enumerate(bounds)]
        expected = math.fsum(values)
        runs = [dict(b1=a,b2=b,count=bounds.count((a,b))) for a,b in sorted(set(bounds))]
        return dict(runs=runs, seconds=seconds, expected=expected, factors_per_day=86400*expected/seconds,
                    any_factor=1-math.prod(1-p for p in values))

    homogeneous = [candidate([b]*n) for b in times]
    best_fixed = max(homogeneous,key=lambda r:r["factors_per_day"])
    upper,(first,a,b,weight) = relaxation(times,probs,cpu,n)
    options = [best_fixed]
    for amount in {math.floor((n-1)*weight),math.ceil((n-1)*weight)}:
        options.append(candidate([first]+[a]*amount+[b]*(n-1-amount)))
    best = max(options,key=lambda r:r["factors_per_day"])
    require(best["factors_per_day"] <= 86400*upper*(1+1e-12),"relaxation violated")
    return dict(active_bounds=candidate([PAIR]*n),best_uniform=best_fixed,feasible=best,
                rate_upper_per_day=86400*upper,
                maximum_gain_over_uniform=86400*upper/best_fixed["factors_per_day"]-1,
                gap_to_feasible=86400*upper/best["factors_per_day"]-1)


def check_small():
    # Exhaustive comparisons include repeated speeds and tie cases at the CPU rate.
    times = {0:1,1:2,2:2,3:5}
    for cpu in (0.5,1.5,2,3,6):
        probs = {i:[(i+j+1)/12 for j in range(3)] for i in times}
        upper,_ = relaxation(times,probs,cpu,3)
        for triple in itertools.product(times,repeat=3):
            ready = finish = 0.0
            for i in triple:
                ready += times[i]
                finish = max(finish,ready)+cpu
            require(finish>=wall([times[i] for i in triple],cpu), "unexpected cheaper ordering")
            require(sum(probs[i][j] for j,i in enumerate(triple))/finish<=upper+1e-12,"bad bound")


def evaluate():
    check_small()
    audit = read(HERE/"audit.json")
    first,second = audit["jobs"]
    require(all(int(j["gcd"],16)==1 for j in audit["jobs"]),"screen a cofactor first")
    targets,bounds,probs = grid()
    return dict(targets=targets,choices_per_input=len(bounds),assignments=len(bounds)**len(targets),
                isolated=compare(price(first,bounds),probs,second["gcd_wall"]),
                concurrent=compare(price(second,bounds),probs,first["gcd_wall"]))


if __name__=="__main__":
    require(sys.argv[1:] in ([],["--record"]),"usage: mix.py [--record]")
    result = evaluate()
    path = HERE/"mix.json"
    if sys.argv[1:]:
        with path.open("x") as out:
            json.dump(result,out,indent=2,allow_nan=False)
            out.write("\n")
    require(result==read(path),"model drift")
    for key in ("isolated","concurrent"):
        print(key,result[key]["best_uniform"],result[key]["maximum_gain_over_uniform"])
