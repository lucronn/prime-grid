"""Measure factor-screen coverage against nearby published Mersenne factors."""
from bisect import bisect_right
from collections import defaultdict
import csv
import gzip
from hashlib import sha256
import json
from math import gcd, isqrt, lcm, prod
from pathlib import Path
import re
import statistics
import sys

here = Path(__file__).resolve().parent
race = here.parent
base = race.parents[1]
datadir = base/"prime-candidate-shortcut/20261215"
sys.path.insert(0,str(Path.home()/"Projects/eff-prime-search"))
from rank_public_effort import pm1_model


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def sieve(limit):
    keep = bytearray([1]) * (limit+1)
    keep[0:2] = bytes(2)
    for d in range(2,isqrt(limit)+1):
        if keep[d]:
            keep[d*d::d] = bytes(len(range(d*d,limit+1,d)))
    return [n for n,flag in enumerate(keep) if flag]


def histories():
    history = json.loads((datadir/"deep-screen.json").read_bytes())
    factors = defaultdict(set)
    for report in history["sources"]:
        raw = gzip.decompress((datadir/report["file"]).read_bytes())
        require(sha256(raw).hexdigest() == report["sha256"], "factor report changed")
        data = re.search(r"<pre [^>]+>(.*?)</pre>",raw.decode(),re.S)[1]
        for row in csv.DictReader(data.strip().splitlines()):
            p,q = int(row["Exponent"]),int(row["Factor"])
            require(pow(2,p,q) == 1 and (q-1)%(2*p) == 0 and pow(3,q-1,q) == 1,
                    "invalid factor or period")
            factors[p].add(q)
    require(sum(map(len,factors.values())) == history["verified_factors"] and
            len(factors)+history["untested"] == history["prime_exponents"], "incomplete history")
    return history["untested"], {p:qs for p,qs in factors.items() if min(qs) >= 2**76}


def first_hit(p, q, prime_divisors, smooth, b1):
    x = pow(3, 2*p*smooth % (q-1), q)
    if x == 1:
        return 1
    # The order of x divides (q-1)/(2p). If a single extra prime
    # makes the power unity, it must divide this integer.
    for r in prime_divisors:
        if r > b1 and pow(x,r,q) == 1:
            return r
    return None


def lcm_to(primes,bound):
    powers = []
    for r in primes:
        if r > bound:
            break
        t = r
        while t*r <= bound:
            t *= r
        powers.append(t)
    while len(powers)>1:
        powers = [prod(powers[i:i+16]) for i in range(0,len(powers),16)]
    return powers[0]


def conventional(primes, b1, b2):
    # Count the D=210, 24-entry schedule. One product per distinct
    # (center,absolute offset) and two per advance of the center.
    start, end = bisect_right(primes,b1), bisect_right(primes,b2)
    if start == end:
        return 0
    items = set()
    for r in primes[start:end]:
        k = (r+105)//210
        items.add((k,abs(r-k*210)))
    return len(items) + 2*(max(items)[0]-min(items)[0])


def compare():
    coverage = json.loads((here/"coverage.json").read_bytes())
    targets = [r["p"] for r in coverage["prp_without_recorded_pm1"] if r["tf"] == 76]
    require(len(targets)==11 and all(340120457<=p<=340135417 for p in targets),
            "unexpected target group")
    prior = json.loads((race/"metal-replay/stream.json").read_bytes())
    square = prior["metal"]["seconds"]/2048
    samples = [float(x.split()[2]) for x in (race/"scaled-table-control/run.log").read_text().splitlines()
               if x.startswith("SAMPLE 24 ")]
    require(len(samples) == 6, "missing timing")
    product = statistics.median(samples)/1000
    stat = (base/"pminus1-b10000/p344700023.stat").read_text()
    m,s = re.search(r"Time for GCD = 00:(\d+):([0-9.]+)",stat).groups()
    gcd_seconds = 60*int(m)+float(s)
    survive = pm1_model(datadir/"pm1prob.c")
    untested, factors = histories()
    population = untested + len(factors)
    require(population == 705,"wrong historical denominator")
    cap = 2000000
    primes = sieve(cap)
    divisors = {}
    for p,qs in factors.items():
        for q in qs:
            n = (q-1)//(2*p)
            divisors[p,q] = [r for r in primes if n%r == 0]
    rows = []
    for b1 in (1000,2000,3000,5000,7500,10000,15000,20000,30000,50000,75000,100000,200000):
        smooth = lcm_to(primes,b1)
        lengths = [(2*p*smooth).bit_length()-1 for p in targets]
        hits = {key:first_hit(*key,primes_in_k,smooth,b1) for key,primes_in_k in divisors.items()}
        for multiplier in (1,2,4,8,12,16,24,32,48,64,100):
            b2 = multiplier*b1
            if b2>cap:
                break
            observed = {p for (p,q),r in hits.items() if r is not None and r<=b2}
            probabilities = [1-survive(p,76,b1,b2) for p in targets]
            operations = conventional(primes,b1,b2)
            # Single terminal GCD. Stage-one hits persist in every stage-two
            # difference. Ignore initialization, checkpoints and any recovery.
            jobs = [length*square + operations*product for length in lengths]
            seconds = sum(jobs)+len(targets)*gcd_seconds
            # One GPU and one concurrent CPU GCD. The CPU must wait until
            # the residue for the next parent has arrived and it is free.
            ready = finished = 0
            for job in jobs:
                ready += job
                finished = max(ready,finished)+gcd_seconds
            rows.append(dict(b1=b1,b2=b2,products=operations,observed=len(observed),
                             seconds=seconds,expected=sum(probabilities),
                             probability_any=1-prod(1-x for x in probabilities),
                             per_day=86400*sum(probabilities)/seconds,
                             overlap_seconds=finished,
                             overlap_per_day=86400*sum(probabilities)/finished))
    # Select solely by the model and measured cost proxies. Use historical
    # coverage only after selection to avoid picking lucky parameter values.
    best = max(rows,key=lambda row:row["per_day"])
    overlapped = max(rows,key=lambda row:row["overlap_per_day"])
    all_probabilities = [1-survive(row["p"],row["tf"],best["b1"],best["b2"])
                         for row in coverage["prp_without_recorded_pm1"]]
    # Check the selected interval again with the exact divisibility
    # condition on q-1, independently of the base-3 order calculation.
    smooth = lcm(*range(1,best["b1"]+1))
    witnesses = []
    for p, q in divisors:
        k = (q-1)//(2*p)
        r = k//gcd(k,smooth)
        if r != 1 and not best["b1"] < r <= best["b2"]:
            continue
        if any(r%d == 0 for d in range(2,isqrt(r)+1)):
            continue
        require(pow(3,2*p*smooth*r,q) == 1, "invalid smoothness witness")
        witnesses.append(dict(p=p, q=str(q), extra_prime=r))
    require(len({row["p"] for row in witnesses}) == best["observed"], "coverage differs")
    return dict(targets=targets,history_population=population,history_known_factors=len(divisors),
                square_seconds=square,product_seconds=product,gcd_seconds=gcd_seconds,
                best=best,overlapped=overlapped,witnesses=witnesses,
                all_52_at_serial_bounds=1-prod(1-x for x in all_probabilities),
                estimated_seconds_per_new_cofactor=86400/best["per_day"],rows=rows)


if __name__ == "__main__":
    print(json.dumps(compare(),indent=2))
