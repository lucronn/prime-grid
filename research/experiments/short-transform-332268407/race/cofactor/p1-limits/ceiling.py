"""Optimistic throughput of full-coverage, two-orders-per-item P-1 schedules."""
from bisect import bisect_right
from hashlib import sha256
import json
from math import fsum, isclose, log
from pathlib import Path
import sys

here=Path(__file__).resolve().parent
archive=here.parent
sys.path.insert(0,str(archive))
from yield_model import datadir, lcm_to, require, sieve
from rank_public_effort import pm1_model

def read(path):
    return json.loads(path.read_bytes())

def estimate():
    model=read(archive/"yields.json")
    plans=read(archive/"p1-pairs/plans.json")
    goals=read(archive/"p1-records/audit.json")["primenet"]
    targets=goals["targets"]
    require(targets==model["targets"]==plans["targets"] and len(targets)==11 and
            goals["target_tf_bits"]==76 and not goals["target_recorded_pm1"], "different targets")
    raw=datadir/"pm1prob.c"
    require(sha256(raw.read_bytes()).hexdigest()==read(datadir/"effort-ranking.json")["pm1_source_sha256"],
            "unknown probability table")
    survival=pm1_model(raw)
    grid=model["rows"]
    require(len(grid)==len({(r["b1"],r["b2"]) for r in grid})==123,"grid changed")
    primes=sieve(max(r["b2"] for r in grid))
    n=len(targets)
    g=model["gcd_seconds"]
    sq=model["square_seconds"]
    mul=model["product_seconds"]
    require(mul>=sq and sq>0 and g>0, "invalid costs")

    # The largest seed 3^a fitting before reduction has a+1 <= 2^28
    # for all 11 p. A multiply or a multiply fused with an extra factor
    # of 3 can at most double max(a+1). Round the bound down in our favor.
    require(max(targets)<(1<<28)*log(3,2), "seed exponent bound")
    exponents={b1:lcm_to(primes,b1) for b1 in {r["b1"] for r in grid}}
    rows=[]
    for row in grid:
        b1,b2=row["b1"],row["b2"]
        count=bisect_right(primes,b2)-bisect_right(primes,b1)
        # When 0 < |kD +/- j| < (B1+1)^2, no endpoint can contain
        # two prime orders above B1. Give away all setup, giant updates
        # and the first difference, and pair every possible remaining order.
        items=(count+1)//2
        products=max(0,items-1)
        individual=[]
        for p in targets:
            exponent=2*p*exponents[b1]
            steps=(exponent+1).bit_length()-1-28
            time=steps*sq+products*mul
            chance=1-survival(p,76,b1,b2)
            individual.append((time,chance,steps))
        require(isclose(fsum(z[1] for z in individual),row["expected"],rel_tol=1e-11),
                "model odds changed")
        # With serial GPU jobs the batch takes >= sum(time_i)+g, even
        # with all earlier GCDs free. Distribute g equally. A weighted
        # average of job rates cannot exceed the largest individual rate.
        limit=max(86400*chance/(time+g/n) for time,chance,_ in individual)
        rows.append(dict(b1=b1,b2=b2,prime_orders=count,min_items=items,min_products=products,
                         min_steps=min(t[2] for t in individual),min_gpu_seconds=min(t[0] for t in individual),
                         upper_factors_per_day=limit))
    winner=max(rows,key=lambda r:r["upper_factors_per_day"])
    best=winner["upper_factors_per_day"]
    comparisons=[]
    for interval in plans["ranges"]:
        bounds=(interval["b1"],interval["b2"])
        row,=[r for r in grid if (r["b1"],r["b2"])==bounds]
        for slots in ("reference","24","48","96"):
            plan=interval["plans"][slots]
            require(plan["primes"]==bisect_right(primes,bounds[1])-bisect_right(primes,bounds[0]),
                    "coverage changed")
            rate=86400*row["expected"]/plan["overlap_seconds"]
            comparisons.append(dict(b1=bounds[0],b2=bounds[1],slots=slots,
                overlapped_minutes=plan["overlap_seconds"]/60,modeled_factors_per_day=rate,
                rate_ceiling_ratio=best/rate))
    return dict(targets=targets,grid_size=len(grid),optimistic_best=winner,comparisons=comparisons,
                unit="modeled factors per 24h at the measured Mac costs, extrapolated from eleven jobs",
                rows=rows)

if __name__=="__main__":
    result=estimate()
    if sys.argv[1:]==["--record"]:
        with (here/"ceiling.json").open("x") as f:
            json.dump(result,f,indent=2)
    require(read(here/"ceiling.json")==result,"replay differs")
    print(result["optimistic_best"])
    print(*result["comparisons"][:4],sep="\n")
