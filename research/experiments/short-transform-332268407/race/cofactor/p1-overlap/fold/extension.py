"""Model P-1 beyond a published second bound with a shorter first exponent.

Use the archived TF/PRP reports and Prime95's tabulated smoothness function.
This grants a reusable PRP to every entry for the upper estimates. A smaller
subset has complete verified type-1 base-3 residues with no reported errors.
"""
from bisect import bisect_right
from collections import defaultdict
import csv
from functools import lru_cache
from hashlib import sha256
import json
import math
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
CF = HERE.parents[1]
sys.path.insert(0,str(CF))
from yield_model import datadir, lcm_to, require, sieve
from rank_public_effort import dickman_rho

sys.path.insert(0,str(CF/"wide/b75"))
from opportunities import lines, read

BOUNDS = (2000,3000,5000,7500,10000,15000,20000,30000,40000,50000,65000,75000,100000,150000,200000,300000)
WIDTHS = (60000,120000,150000,180000,240000,320000,400000,480000,600000,750000,850000,1000000,
          1200000,1500000,1800000,2200000,2600000,3000000)
MAX_P = 369177120
LIMIT = (1<<32)-8192
BREAK = 14000000
MIN_SECONDS = 0.005
GCD_SECONDS = 150


def inventory():
    header,*data = lines("all-prp.csv.gz")
    count = int(header.split()[0])
    require(header==f"{count} Verified PRP test results","wrong archive category")
    good = defaultdict(set)
    for record in csv.DictReader(data[:count+1]):
        if (record["ResidueType"]=="1" and record["ResidueBase"]=="3"
                and not record["Error code"] and len(record["Residue"])==16):
            good[int(record["Exponent"])].add(int(record["Residue"],16))
    rows = []
    for record in csv.DictReader(lines("tf-prp.csv.gz")):
        p = int(record["Exponent"])
        if p > MAX_P or not record["P-1 B1"]:
            continue
        a,lo = int(record["P-1 B1"]),int(record["P-1 B2"])
        tf = int(record["TF"])
        require(332192807<=p and 77<=tf and 100000<=a<=lo,"changed record")
        rows.append((p,tf,a,lo,len(good[p])==1))
    require(len(set(r[0] for r in rows))==len(rows)==2239,"different parent inventory")
    return rows


def upper_function():
    table = datadir/"pm1prob.c"
    require(sha256(table.read_bytes()).hexdigest()==read(datadir/"effort-ranking.json")["pm1_source_sha256"],
            "changed Dickman table")
    rho = dickman_rho(table)
    require(all(rho(i/1000)>=rho((i+1)/1000) for i in range(7100)), "nonmonotone smoothness")
    delta = math.log2((1+2**.25)/2)

    @lru_cache(maxsize=None)
    def sum_at(tf,b,hi):
        # For each quarter-bit bin of the existing model, evaluate rho at
        # the most favorable p and the largest possible extra prime. The
        # tabulated function is zero after 7.05.
        scale = math.log2(b)
        start = tf+delta-math.log2(2*MAX_P)-math.log2(hi)
        end = max(0,math.ceil(4*(7.06*scale-start)))
        return math.fsum(rho((start+i*.25)/scale)/(4*tf+i+.5) for i in range(end))

    def bound(tf,b,lo,hi,width):
        # log(v_max/v_min) for the measure dv/v where v=log_b(order).
        # The log width decreases with the lower endpoint, so the same
        # expression also works for a bucket of different lower endpoints.
        mass = math.log1p(math.log1p(width/lo)/math.log(lo))
        return mass*sum_at(tf,b,hi)

    return bound


def evaluate():
    rows = inventory()
    fits = [row for row in rows if row[3]+min(WIDTHS)<=LIMIT]
    require(len(fits)==2237 and max(r[3] for r in fits)+max(WIDTHS)<=LIMIT,"unsupported interval")
    near = [r for r in fits if r[3]<BREAK]
    groups = defaultdict(list)
    for p,tf,a,lo,verified in near:
        groups[tf,a,lo].append(p)
    primes = sieve(max(k[2] for k in groups)+max(WIDTHS))
    steps = {}
    for b in BOUNDS:
        e = 2*332192807*lcm_to(primes,b)
        steps[b] = (e+1).bit_length()-1-28
    upper = upper_function()
    cases = []
    for (tf,a,lo),parents in groups.items():
        lower_count = bisect_right(primes,lo)
        for width in WIDTHS:
            hi = lo+width
            n = bisect_right(primes,hi)-lower_count
            # A plan tracking kD ± j below lo^2 covers at most two
            # prime orders per difference. Give it the first item free.
            require(hi<lo*lo and n>2,"unexpected range")
            products = (n+1)//2-1
            for b in BOUNDS:
                if b>a:
                    break
                chance = upper(tf,b,lo,hi,width)
                cases.append((chance,(steps[b]+products)*MIN_SECONDS,min(parents),b,lo,width))
    low_count = len(cases)

    # Larger prior bounds: give away ALL stage-two products. Use the most
    # favorable depth, width and original B1 throughout each doubling bucket.
    top = max(r[3] for r in fits)
    left = BREAK
    while left<=top:
        right = min(2*left,top)
        for b in BOUNDS:
            chance = upper(77,b,left,right+max(WIDTHS),max(WIDTHS))
            cases.append((chance,steps[b]*MIN_SECONDS,None,b,left,max(WIDTHS)))
        left = right+1

    # An overlapping batch takes at least max(sum(A_i),n*g), and hence at
    # least any convex combination of the two. Price each job at its share.
    def endpoint(weight):
        def rate(case):
            return 3600*case[0]/(weight*case[1]+(1-weight)*GCD_SECONDS)
        best = max(cases,key=rate)
        return dict(weight=weight,rate_per_hour=rate(best),example=best)
    best = min((endpoint(j/100) for j in range(101)),key=lambda row:row["rate_per_hour"])
    earlier = read(HERE.parent/"mix.json")
    fresh = earlier["concurrent"]["best_uniform"]["factors_per_day"]/24
    return dict(rows=len(rows),stage_one_only=sum(a==lo for p,tf,a,lo,v in rows),
                fit=len(fits),verified_complete=sum(row[-1] for row in fits),
                small_bounds=len(near),groups=len(groups),near_cases=low_count,
                optimistic=best,free_gcd=endpoint(1),fresh_factor_rate=fresh,
                ratio_to_fresh=best["rate_per_hour"]/fresh,
                seconds_per_operation=MIN_SECONDS,seconds_gcd=GCD_SECONDS)


if __name__=="__main__":
    require(sys.argv[1:] in ([],["--record"]),"usage: extension.py [--record]")
    result = evaluate()
    path = HERE/"extension.json"
    if sys.argv[1:]:
        with path.open("x") as out:
            json.dump(result,out,indent=2,allow_nan=False)
            out.write("\n")
    require(json.loads(json.dumps(result))==read(path),"projection changed")
    print(result)
