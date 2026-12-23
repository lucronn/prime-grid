"""Read the actual negative P-1 products and extract paired prime-order exclusions."""
from array import array
import base64
from bisect import bisect_left
from functools import lru_cache
from hashlib import sha256
import json
from math import gcd, isqrt
from pathlib import Path
import sys
import zlib

HERE = Path(__file__).resolve().parent
CF = HERE.parent
sys.path.insert(0,str(CF))
from yield_model import sieve, lcm_to, require

LIMIT = 1 << 76
WHEEL = 4*3*5*7
SMALL = sieve(180000)


def read(path):
    return json.loads(path.read_bytes())


def report(folder,audit,key="hashes",name="report.json"):
    body = (folder/name).read_bytes()
    require(sha256(body).hexdigest()==audit[key][name],"changed transcript")
    data = json.loads(body)
    require(data.get("done") and not data.get("error"),"unfinished transcript")
    return data


def runs():
    first = CF/"p1-pilot"
    audit = read(first/"audit.json")
    data = report(first,audit,"files")
    gpu = audit["gpu"]
    require(audit["gcd"]["gcd"]=="1" and audit["gcd"]["acc"]==gpu["acc"]["sha256"],"pilot GCD")
    yield gpu["p"],gpu["b1"],gpu["b2"],data["items"],gpu["plan"]

    pair = CF/"p1-overlap"
    audit = read(pair/"audit.json")
    data = report(pair,audit)
    for row,job in zip(data["trials"],audit["jobs"],strict=True):
        require(int(job["gcd"],16)==1 and row["p"]==job["p"] and
                row["files"]["acc"]["sha256"]==job["acc"]["sha256"],"pair GCD")
        yield job["p"],*audit["bounds"],row["items"],job["plan"]

    last = pair/"fold"
    audit = read(last/"result.json")
    row, = report(last,audit,name="retry/report.json")["trials"]
    require(int(audit["gcd"]["factor"],16)==1 and row["p"]==audit["gcd"]["p"] and
            row["files"]["acc"]["sha256"]==audit["gcd"]["acc"],"folded GCD")
    yield row["p"],10000,160000,row["items"],audit["gpu"]["plan"]


def paired_items(b1,b2,encoded,plan):
    lines = zlib.decompress(base64.b64decode(encoded)).decode().splitlines()
    d,m,slots,first,stop,pairs = map(int,lines[0].split())
    require((d,slots,pairs)==(plan["d"],plan["table_size"],plan["pairs"]),"wrong plan")
    orders = {r for r in SMALL if b1<r<=b2}
    seen = set()
    found = {}
    for line in lines[1:]:
        k,n = map(int,line.split())
        require(first<=k<stop and 0<n<m and gcd(n,d)==1,"invalid item")
        a,b = k*d-n,k*d+n
        seen.update({a,b} & orders)
        if a in orders and b in orders:
            require((a,b) not in found,"duplicate pair")
            found[a,b] = (k*d,n)
    # A scheduled single can include an endpoint already covered by a pair.
    require(seen==orders and len(found)>=pairs and len(lines)==1+plan["differences"]
            and len(orders)-plan["differences"]==pairs,"coverage")
    return found


@lru_cache(maxsize=2)
def divisors(b1):
    """All h | lcm(1..b1) up to a strict bound on 2^77/(2prs)."""
    high = LIMIT//(340120457*(b1+1)**2)
    good = bytearray([1])*(high+1)
    for prime in sieve(high):
        power = prime
        while power<=b1:
            power *= prime
        if power<=high:
            good[power::power] = bytes(high//power)
    buckets = [array("I") for _ in range(WHEEL)]
    for h in range(1,high+1):
        if good[h]:
            buckets[h%WHEEL].append(h)
    smooth = lcm_to(SMALL,b1)
    require(all(bool(good[h])==(smooth%h==0)
                for h in range(1,high+1,113)),"smoothness sample")
    return high,buckets,smooth


@lru_cache(maxsize=WHEEL)
def allowed(a):
    # q = 2*a*h+1 is ±1 mod 8 and coprime to 3,5,7.
    return [i for i in range(WHEEL) if (a*i)%4 in (0,3) and gcd(2*a*i+1,105)==1]


def witness(p,r,s,left,right,buckets,smooth):
    # One independent primality certificate per pair if the band allows it.
    # Lucas/Pocklington with a single witness 3 and known product p*r*s.
    a = p*r*s
    for i in allowed(a%WHEEL):
        values = buckets[i]
        for j in range(bisect_left(values,left),bisect_left(values,right)):
            h = values[j]
            q = 2*a*h+1
            if pow(3,q-1,q)!=1:
                continue
            if any(gcd(pow(3,(q-1)//b,q)-1,q)!=1 for b in (p,r,s)):
                continue
            require(a*a>q and LIMIT<=q<2*LIMIT and smooth%h==0,"invalid certificate")
            x = pow(3,(2*p*smooth)%(q-1),q)
            require(pow(x,r*s,q)==1 and pow(x,r,q)!=1 and pow(x,s,q)!=1,
                    "order is not the product of the pair")
            require(pow(2,p,q)!=1,"unexpected new divisor")
            return h,q,x
    return None


def analyze(p,b1,b2,encoded,plan):
    require(p>=340120457 and p>b2 and all(p%r for r in SMALL if r<=isqrt(p)),
            "need a verified prime exponent")
    pairs = paired_items(b1,b2,encoded,plan)
    limit,buckets,smooth = divisors(b1)
    total = 0
    positive = []
    for index,((r,s),(a,b)) in enumerate(sorted(pairs.items())):
        m = p*r*s
        # 2*m*h+1 must lie in [2^76,2^77).
        left = (LIMIT-2)//(2*m)+1
        right = (2*LIMIT-2)//(2*m)+1
        require(1<=left<right<=limit+1 and m%105!=0,"factor range")
        count = 0
        for i in allowed(m%WHEEL):
            v = buckets[i]
            count += bisect_left(v,right)-bisect_left(v,left)
        total += count
        # Cross-check three complete intervals directly, using short ranges.
        if index>=len(pairs)-3:
            brute = sum(smooth%h==0 and (2*m*h+1)%8 in (1,7)
                        and gcd(2*m*h+1,105)==1 for h in range(left,right))
            require(count==brute,"brute interval mismatch")
        hit = witness(p,r,s,left,right,buckets,smooth)
        if hit:
            h,q,x = hit
            require(a*a-b*b==r*s and pow(x,a*a,q)==pow(x,b*b,q),"pair failure")
            positive.append((r,s,h,q))
    require(positive,"no controls")
    return dict(p=p,b1=b1,b2=b2,pairs=len(pairs),positions=total,certified_examples=len(positive),
                example=positive[0],samples_sha256=sha256(json.dumps(positive).encode()).hexdigest(),
                plan_sha256=sha256(encoded.encode()).hexdigest())


def evaluate():
    rows = [analyze(*data) for data in runs()]
    require([r["p"] for r in rows]==[340120457,340124137,340125937,340127537],"wrong cohort")
    return dict(lower=LIMIT,upper=2*LIMIT,rows=rows,
                positions=sum(r["positions"] for r in rows),
                certified_examples=sum(r["certified_examples"] for r in rows))


if __name__=="__main__":
    require(sys.argv[1:] in ([],["--record"]),"usage: extras.py [--record]")
    result = json.loads(json.dumps(evaluate()))
    output = HERE/"extras.json"
    if sys.argv[1:]:
        with output.open("x") as f:
            json.dump(result,f,indent=2)
            f.write("\n")
    require(read(output)==result,"record changed")
    print(result["positions"],result["certified_examples"])
    for row in result["rows"]:
        print(row["p"],row["pairs"],row["positions"],row["certified_examples"],row["example"])
