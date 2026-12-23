"""Compare full-coverage second-stage maps and replay every claimed prime order."""
from collections import Counter
from hashlib import sha256
import json
from math import gcd
from pathlib import Path
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
CF = HERE.parent
sys.path.insert(0,str(CF))
sys.path.insert(0,str(CF/"p1-pairs"))
from plan import addition_chain
from yield_model import histories, first_hit, lcm_to, sieve, require

B1, B2 = 10000, 160000
PRIMES = sieve(B2)
ORDERS = [r for r in PRIMES if r > B1]
SMOOTH = lcm_to(PRIMES,B1)


def read(file):
    return json.loads(file.read_bytes())


def differences(start, step, degree):
    """First column of the forward difference table for t**degree."""
    row = [(start+j*step)**degree for j in range(degree+1)]
    values = []
    while row:
        values.append(row[0])
        row = [b-a for a,b in zip(row,row[1:])]
    return values


def advance(count,degree):
    # Stop advancing each order as soon as its values are no longer used.
    require(count>=degree,"short progression")
    return count*degree-degree*(degree-1)//2


def setup(babies,d,degree,lo):
    # Build the powers needed to start both progressions. The table is
    # filled by advancing over all odd offsets, including those not kept.
    little = differences(1,2,degree)
    big = differences(lo*d,d,degree)
    little_chain = addition_chain(little, 2)
    big_chain = addition_chain(big, 2)
    table_steps = advance((max(babies)-1)//2,degree)
    return len(little_chain)+len(big_chain)+table_steps


def controls():
    _, records = histories()
    samples = []
    for p,qs in sorted(records.items()):
        for q in sorted(qs):
            h = (q-1)//(2*p)
            divisors = (r for r in ORDERS if h%r==0)
            order = first_hit(p,q,divisors,SMOOTH,B1)
            samples.append((p,q,order))
    require(len(samples)==78 and sum(order is not None for _,_,order in samples)==6,
            "control population changed")
    return samples


def replay(row,jobs,samples):
    """Multiply exactly the selected differences modulo published divisors."""
    d,degree = row["wheel"],row["degree"]
    first,last = row["first"],row["last"]
    babies = set(n for k,n in jobs)
    results = []
    for p,q,order in samples:
        require(pow(3,q-1,q)==1,"unverified period")
        x = pow(3,(2*p*SMOOTH)%(q-1),q)
        h = (q-1)//(2*p)
        period = h//gcd(h,SMOOTH)
        require(pow(x,period,q)==1,"bad reduced period")

        def powers(start,step,count):
            values = differences(start,step,degree)
            by_exponent = {1:x}
            for total,a,b in addition_chain(values,2):
                by_exponent[total] = by_exponent[a]*by_exponent[b]%q
            state = [by_exponent[e] for e in values]
            result = {}
            for i in range(count+1):
                pos = start+step*i
                require(state[0]==pow(x,pow(pos,degree,period),q),"broken finite difference")
                result[pos] = state[0]
                for j in range(min(degree,count-i)):
                    state[j] = state[j]*state[j+1]%q
            return result

        big = powers(first*d,d,last-first)
        small = powers(1,2,(max(babies)-1)//2)
        product = 1
        for k,n in jobs:
            product = product*(big[k*d]-small[n])%q
        if order is None:
            require(product!=0,"additional factor in historical sample")
        else:
            require(product==0 and pow(x,order,q)==1, "lost historical factor")
            results.append(p)
    return results


def check(description,packed,indices):
    degree,d,slots,multi,excess,items,lower = map(int,description.split())
    lo,hi = (B1+1+d//2)//d,(B2+d//2)//d
    it = map(int,packed.split())
    jobs = list(zip(it,it,strict=True))
    witness = list(map(int,indices.split()))
    require(len(jobs)==items and jobs==sorted(set(jobs)) and 0<lower<=items,"bad item count")
    require(len(witness)==len(ORDERS)==13454,"incomplete assignments")
    require(slots+degree+1==117 and degree in (2,4,6,8,10,12),"unknown shape")
    table = [n for n in range(1,d*4) if gcd(n,d)==1][:slots]
    required = sum(gcd(n,d)==1 for n in range(1,d//2))
    require(len(table)==slots and slots>=required,"undersized table")
    allowed = set(table)
    for k,n in jobs:
        require(lo<=k<=hi and n in allowed and k*d>n, "out of bounds")
    for r,index in zip(ORDERS,witness):
        require(0<=index<len(jobs),"invalid witness index")
        k,n = jobs[index]
        require(pow(k*d,degree,r)==pow(n,degree,r),"difference misses required prime order")
    sizes = Counter(Counter(witness).values())
    initial = setup(table,d,degree,lo)
    updates = advance(hi-lo,degree)
    # Assign the first difference to the accumulator in the arithmetic model.
    # Stock PRPLL initializes at one and also performs two updates per k.
    summary = dict(degree=degree,wheel=d,slots=slots,first=lo,last=hi,
                   items=items,assigned_histogram={str(k):v for k,v in sorted(sizes.items())},
                   packed_multi=multi,packed_excess=excess,setup=initial,advances=updates,
                   total=initial+updates+items-1,minimum_items=lower,
                   lower_with_free_setup=lower+updates-1,
                   schedule_sha256=sha256(packed).hexdigest())
    return summary,jobs


def evaluate():
    rows = []
    winners = {}
    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp)/"cover"
        subprocess.run(["clang++","-std=c++20","-Wall","-Wextra","-Werror","-O3",
                        str(HERE/"cover.cpp"),"-o",str(out)],check=True)
        data = subprocess.check_output([out]).splitlines()
    itr = iter(data)
    for description,packed,indices in zip(itr,itr,itr,strict=True):
        row,jobs = check(description,packed,indices)
        rows.append(row)
        degree = row["degree"]
        if degree not in winners or row["total"]<winners[degree][0]["total"]:
            winners[degree] = row,jobs
    require(len(set((r["degree"],r["wheel"]) for r in rows))==len(rows)==112,
            "changed benchmark grid")
    samples = controls()
    for winner,jobs in winners.values():
        winner["recovered_exponents"] = replay(winner,jobs,samples)
    best,jobs = min(winners.values(),key=lambda pair:pair[0]["total"])
    require((best["degree"],best["wheel"],best["slots"])==(2,210,114),"changed winner")
    previous = read(CF/"p1-overlap/fold/result.json")["gpu"]["plan"]
    require(previous["table_size"]==114 and previous["primes"]==len(ORDERS)
            and previous["historical_hits"]==best["recovered_exponents"],"prior result changed")
    native = best["items"]+2*(best["last"]-best["first"]+1)
    stock = dict(previous_items=previous["differences"],new_items=best["items"],
                 previous_products=previous["n_mul"],new_products=native,
                 percent_saved=100*(1-native/previous["n_mul"]))
    # Only the existing quadratic map has a stock-host adapter.
    report = dict(orders=len(ORDERS),checks=len(ORDERS)*len(rows),baseline=stock,
                  best_by_degree=[p[0] for p in winners.values()],
                  grid_lower=min(r["lower_with_free_setup"] for r in rows),
                  program=sha256((HERE/"cover.cpp").read_bytes()).hexdigest(),rows=rows)
    return report,jobs


if __name__=="__main__":
    require(sys.argv[1:] in ([],["--record"]),"usage: verify.py [--record]")
    report,jobs = evaluate()
    path = HERE/"result.json"
    schedule = HERE/"square.txt"
    text = "".join(f"{k} {n}\n" for k,n in jobs)
    if sys.argv[1:]:
        with path.open("x") as f:
            json.dump(report,f,indent=2,allow_nan=False)
            f.write("\n")
        with schedule.open("x") as f:
            f.write(text)
    require(read(path)==report and schedule.read_text()==text,"schedule or results changed")
    print(report["baseline"],report["grid_lower"])
    for r in report["best_by_degree"]:
        print(r["degree"],r["wheel"],r["items"],r["advances"],r["setup"],r["total"],r["assigned_histogram"])
