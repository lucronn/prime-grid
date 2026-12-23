"""Checked A/B measurements and bounded runs. Default is CPU-only verification."""
import json
from math import gcd
from pathlib import Path
from random import Random
from statistics import median
import sys
import shared as s
from shared import require, lower, upper, here

benchmark_end = lower + 3*(1<<58)
intervals = [(n*lower,(n+1)*lower) for n in (1,2,3)]
record = here/"results.json"


def arithmetic():
    """Exercise word overflow cases against unbounded integers."""
    rng = Random(646)
    check_count = 0
    B = 1<<32
    R = B*B
    for q in [3,5,65537,B-1,B+1,lower+1,2*lower-1,2*lower+1,R-B+1,R-59,R-1]+[
            rng.randrange(lower+1,R,2) for _ in range(1024)]:
        d,c = divmod(q,B)
        v = (3*c)^2
        for _ in range(3):
            v = v*(2-c*v)%B
        require(c*v%B==1,"inverse disagreement")
        for x in [0,1,q//2,q-1,(B-1)%q,B%q,rng.randrange(q)]:
            b,a = divmod(x,B)
            top = a*a//B
            cross = a*b
            mid = (top+2*cross)%B
            high = b*b+(cross>>31)+(mid<top)
            u = a*a*v%B
            carry = u*d+u*c//B
            t = (mid-carry)*v%B
            correction = t*d+t*c//B+carry//B+(mid<carry%B)
            z = high-correction+q*(high<correction)
            require(high==x*x//R and correction==(u+t*B)*q//R and
                    0<=z<q and (R*z-x*x)%q==0,"bad Montgomery square")
            half = (z>>1)+(z%2)*((q>>1)+1)
            require(0<=half<q and (2*R*half-x*x)%q==0,"bad modular half")
            check_count += 1
    return check_count


def verify_ownership(rows):
    # Test every nonempty wheel class at both the smallest and largest
    # possible 2-part. 3-adic eligibility for later rows is automatic.
    checked = 0
    for m,gap,exclude,first,last in s.plan(rows,"shared",lower,upper):
        for k in range(2,s.wheel+1,2):
            if exclude and k%exclude==0:
                continue
            power = s.exponent(m,gap,k)
            # Unknown high bits of k when 32 | k allow all later rows.
            largest = k if k%32 else k<<gap
            eligible = [r["m"] for r in rows if m*largest%(2*r["m"])==0]
            require(eligible[0]==m and all(power%(3*n)==0 for n in eligible),"incomplete class")
            checked += 1
    q = 77309411329
    require((q-1)==6*201326592*64 and not s.factor_test(201326592,q)
            and s.factor_test(268435456,q),"bad transfer witness")
    require(s.classify(4076863489,rows)=={} and pow(2,169869312,4076863489)==4076863488,
            "cancelled control was classified as a divisor")
    return checked


def verify(rows,data):
    bench = data["benchmark"]
    bands = data["bands"]
    require([x["mode"] for x in bench]==list(s.modes)+list(reversed(s.modes)),
            "benchmark order changed")
    require(all((x["lo"],x["hi"])==(lower,benchmark_end) for x in bench),"benchmark limits")
    require([(x["lo"],x["hi"]) for x in bands]==intervals and
            all(x["mode"]=="shared" for x in bands),"missing band")
    for item in bench+bands:
        decoded = s.analyze(item["raw"],rows,item["mode"],item["lo"],item["hi"])
        require(all(item[k]==v for k,v in decoded.items()) and
                0<item["seconds"]<=item["wall_seconds"],"incorrect result")
    require(len({(x["powers"],x["positions"]) for x in bench if x["mode"]!="shared"})==1,
            "workload changed between arithmetic kernels")
    require(len({(x["mode"]=="shared",x["powers"],x["positions"]) for x in bench})==2,
            "shared workload changed")
    require(all([h["q"] for h in x["hits"]]==[h["q"] for h in bench[0]["hits"]]
                for x in bench if x["mode"]!="shared"),"different hits")
    require(all({(m,f) for h in x["hits"] for m,f in h["factors"].items()}==
                {(m,f) for h in bands[0]["hits"] if h["q"]<benchmark_end
                 for m,f in h["factors"].items()} for x in bench),"divisor mismatch")
    require(s.sources()==data["sources"] and data["experiment"]==s.digest(Path(__file__)),
            "source changed")
    med = {mode:median(x["seconds"] for x in bench if x["mode"]==mode) for mode in s.modes}
    plain = sum((upper-2)//(12*r["m"])-(lower-2)//(12*r["m"]) for r in rows)
    union = s.union_size(rows,lower,upper)
    require(sum(x["positions"] for x in bands)==union,"incomplete union")
    hits = [h for x in bands for h in x["hits"]]
    rejected = {int(m) for h in hits for m in h["factors"]}
    for h in hits:
        for r in rows:
            m = r["m"]
            q = h["q"]
            divisor = gcd(pow(4,m,q)-pow(2,m,q)+1,q)
            require(divisor==h["factors"].get(str(m),1),"bad hit classification")
    return dict(arithmetic_cases=arithmetic(),wheel_classes=verify_ownership(rows),
                separate=plain,union=union,saved_fraction=1-union/plain,
                median_seconds=med,arithmetic_ratio=med["original"]/med["two_limb"],
                combined_ratio=med["original"]/med["shared"],
                band_seconds=sum(x["seconds"] for x in bands),
                driver_seconds=sum(x["wall_seconds"] for x in bands),
                powers=sum(x["powers"] for x in bands),gmp_checks=sum(x["gmp_checks"] for x in bands),
                hits=hits,survivors=sorted(r["m"] for r in rows if r["m"] not in rejected))


def run(rows):
    require(not record.exists(),"interval already recorded")
    data = dict(sources=s.sources(),experiment=s.digest(Path(__file__)),benchmark=[],bands=[])
    with s.device() as (lock,out):
        data["binaries"] = {mode:s.build(mode,lock,out) for mode in s.modes}
        for mode in s.modes+tuple(reversed(s.modes)):
            data["benchmark"].append(s.execute(rows,mode,lower,benchmark_end,lock,out))
        for lo,hi in intervals:
            data["bands"].append(s.execute(rows,"shared",lo,hi,lock,out))
    data["summary"] = verify(rows,data)
    with record.open("x") as target:
        json.dump(data,target,indent=2)
        target.write("\n")
    return data


if __name__=="__main__":
    rows = s.candidates()
    require(sys.argv[1:] in ([],["--run"]),"expected --run or no arguments")
    if sys.argv[1:]:
        print("preflight",arithmetic(),verify_ownership(rows),flush=True)
        result = run(rows)
    else:
        result = json.loads(record.read_bytes())
        require(verify(rows,result)==result["summary"],"receipt mismatch")
    print(json.dumps(result["summary"],indent=2))
