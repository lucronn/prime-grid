"""Replay the unsieved parity experiment with nice -n 19 python3 -B measure.py."""
from functools import lru_cache
from hashlib import sha256
import json
from math import exp, fsum, gcd, isqrt, log, pi, sqrt
from pathlib import Path
from statistics import stdev
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from parity import odd_roots
from pool import check

EXPONENT = 332_192_808
WIDTH = 27
ROWS = range(18, 41, 2)


def scale(c):
    # Numbers in this progression are coprime to c.
    return 2 if c==2 else 3


def square_sum(c):
    return pi*pi/(8 if c==2 else 9)


def full_model(c):
    # Use the mean log N in the full interval. Also bracket sum scale/log N
    # using lower and upper bounds on the log of each candidate.
    count = 1<<WIDTH
    low_log = EXPONENT*log(2)
    high_log = (EXPONENT+WIDTH)*log(2)+log(c)
    mean = count*scale(c)/(high_log-1)
    extra = mean*(square_sum(c)-1)
    success = exp(-mean-extra)*(mean+mean*mean/2+mean*extra)
    return dict(exponent=EXPONENT, width=WIDTH, prime_mean=mean, false_mean=extra,
                prime_mean_bounds=[count*scale(c)/high_log, count*scale(c)/low_log],
                poisson_success=success, poisson_occupied=1-exp(-mean))


@lru_cache(maxsize=None)
def finite_ratio(c, log_bin):
    # Sensitivity check. Replace log N by log(N/t^2), rounded to a
    # 1/1024-wide log bin. Ignore t>1024 and cofactors below 17.
    # Odd t and N=1 mod 8 imply the putative prime is 1 mod 8.
    a = (log_bin+0.5)/1024
    return fsum(a/((a-2*log(t))*t*t) for t in range(3,1025,2)
                if gcd(t,c)==1 and a-2*log(t)>=log(17))


def enumerate_points(m,c,size):
    # Independent control for the raw parity via positive two-square points.
    step = c<<m
    first = 1+(1<<m)
    last = first+step*(size-1)
    limit = isqrt(last)
    check(limit < 1<<m,"root lifting needs several periods")
    result = bytearray(size)
    for y in range(4,limit+1,4):
        for x in odd_roots(y,m):
            j,r = divmod(x*x+y*y-first,step)
            if r==0 and 0<=j<size:
                result[j] ^= 1
    return result


def bins(m,c,size,target):
    # The only input to the group boundaries is the predicted prime mass.
    # A trailing group that has not reached its target midpoint is dropped.
    mass = 0.
    group = []
    for j in range(size):
        a=log(1+((c*j+1)<<m))
        p=scale(c)/a
        if mass+p/2 >= target:
            yield group
            group = []
            mass = 0.
        group.append((p,p*(square_sum(c)-1),p*finite_ratio(c,int(a*1024))))
        mass += p


def predicted(group):
    # Probability of exactly one or two raw hits including a real prime.
    zero,real,decoy,two = 1.,0.,0.,0.
    for p,f in group:
        neither = 1-p-f
        check(0<neither<1,"invalid model")
        two = two*neither + real*(p+f) + decoy*p
        real,decoy = real*neither + zero*p, decoy*neither + zero*f
        zero *= neither
    return real+two


def analyze(c,m,flags,target):
    size=len(flags)
    check(all(i<=2 for i in flags),"bad classification")
    if m<=20:
        points=enumerate_points(m,c,size)
        check(points==bytearray(i!=0 for i in flags),"two-square mismatch")
    prime_count, false_count = flags.count(1),flags.count(2)
    probabilities = [log(1+((c*j+1)<<m)) for j in range(size)]
    prime_mean = fsum(scale(c)/a for a in probabilities)
    finite_mean = fsum(scale(c)*finite_ratio(c,int(a*1024))/a for a in probabilities)
    offset = 0
    groups = occupied = good = decoys_only = overload = 0
    any_model = success_model = corrected_model = 0.
    for group in bins(m,c,size,target):
        subset=flags[offset:offset+len(group)]
        offset += len(group)
        groups += 1
        primes,decoys = subset.count(1),subset.count(2)
        occupied += primes>0
        good += primes>0 and primes+decoys<=2
        decoys_only += primes==0 and 1<=decoys<=2
        overload += primes+decoys>2
        miss=1.
        for p,_,_ in group:
            miss*=1-p
        any_model += 1-miss
        success_model += predicted((p,d) for p,d,_ in group)
        corrected_model += predicted((p,d) for p,_,d in group)
    return dict(m=m, n=size, sha256=sha256(flags).hexdigest(), primes=prime_count,
                false=false_count, expected_primes=prime_mean,
                expected_false=prime_mean*(square_sum(c)-1), finite_false=finite_mean,
                groups=groups, dropped=size-offset, occupied=occupied, decodable=good,
                decoys_only=decoys_only, overload=overload, expected_occupied=any_model,
                expected_decodable=success_model, finite_decodable=corrected_model)


def aggregate(rows):
    total = {key:sum(row[key] for row in rows)
             for key in rows[0] if key not in ("m","sha256")}
    total["prime_rate_ratio"] = total["primes"]/total["expected_primes"]
    total["false_per_prime"] = total["false"]/total["primes"]
    total["finite_false_per_prime"] = total["finite_false"]/total["expected_primes"]
    for key in ["occupied","decodable","expected_occupied","expected_decodable","finite_decodable"]:
        total[key+"_fraction"] = total[key]/total["groups"]
    # Approximate variation across exponent rows, allowing arbitrary
    # dependencies within each row. Only 12 rows and unequal weights.
    for key in ["expected_decodable","finite_decodable"]:
        delta = (total["decodable"]-total[key])/total["groups"]
        residuals = [r["decodable"]-r[key]-delta*r["groups"] for r in rows]
        total[key+"_delta_se"] = stdev(residuals)*sqrt(len(rows))/total["groups"]
    return total


def factor_rows():
    source=HERE/"factor.cpp"
    with TemporaryDirectory(dir=HERE) as temp:
        exe = Path(temp)/"factor"
        subprocess.run(["clang++","-O3","-std=c++17","-Wall","-Wextra","-isystem",
                        "/opt/homebrew/include",str(source),"-L/opt/homebrew/lib",
                        "-lgmpxx","-lgmp","-o",str(exe)],check=True)
        return subprocess.check_output([str(exe)])


def run():
    data=factor_rows()
    offset=0
    result = dict(source_sha256=sha256((HERE/"factor.cpp").read_bytes()).hexdigest())
    for c in (2,6):
        model=full_model(c)
        rows=[]
        for m in ROWS:
            size=1<<min(16,m-6,53-m)
            flags=data[offset:offset+size]
            check(len(flags)==size,"short row")
            offset+=size
            rows.append(analyze(c,m,flags,model["prime_mean"]))
        result[str(c)]=dict(full=model,totals=aggregate(rows),rows=rows)
    check(offset==len(data) and offset<1_200_000,"bad row count")
    return result


if __name__=="__main__":
    check(sys.argv[1:] in ([],["--record"]),"expected --record or no arguments")
    result=run()
    path=HERE/"result.json"
    if sys.argv[1:]:
        with path.open("x") as out:
            json.dump(result,out,indent=2)
            out.write("\n")
    check(result==json.loads(path.read_bytes()),"different results")
    for c in ("2","6"):
        print(c,result[c]["totals"],result[c]["full"])
