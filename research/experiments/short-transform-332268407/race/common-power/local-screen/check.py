"""Local power-residue controls. Requires python-flint. Run with --record once."""
from collections import Counter
import gzip
from hashlib import sha256
from itertools import combinations
import json
from math import comb, gcd, isqrt, prod
from pathlib import Path
import struct
import sys

from flint import fmpz, fmpz_poly

HERE = Path(__file__).resolve().parent
QUARTETS = HERE.parents[1] / "quartets"
SMALL = [p for p in range(3,4096,2) if all(p%d for d in range(2,isqrt(p)+1))]
SUPPORT = [p for p in SMALL if p<=23]
MODULUS = prod(SUPPORT)


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def degree_limits():
    m = 1<<23
    orders = {}
    for p in range(3,65536,2):
        if not fmpz(p).is_prime():
            continue
        d = 1
        root = p
        while root!=1:
            root = root*root % m
            d *= 2
            check(d<=m//4,"unexpected local order")
        # Independent evaluation via the lifting-the-exponent identity.
        divisor = max((p-1)&(1-p),(p+1)&(-1-p))
        check(d*divisor==m,"wrong residue degree")
        orders[p] = d
    results = []
    for cutoff in (23,1023,4095,65535):
        least = min(d for p,d in orders.items() if p<=cutoff)
        witnesses = [p for p,d in orders.items() if p<=cutoff and d==least]
        results.append(dict(cutoff=cutoff,minimum_degree=least,primes=witnesses))
    return results


def cyclotomic_controls():
    counts = Counter()
    for s in range(2,8):
        m = 1<<s
        defining = fmpz_poly.cyclotomic(m)
        for e in range(1,6*m+1):
            if e==m:
                continue
            witness = fmpz_poly.cyclotomic(e)
            norm = abs(int(defining.resultant(witness)))
            odd = e//(e&-e)
            if e//odd==m:
                factors = fmpz(odd).factor()
                value = int(factors[0][0]) if len(factors)==1 else 1
                check(witness%defining==fmpz_poly([value]), "wrong exceptional value")
                check(norm==value**(m//2), "wrong constant norm")
                counts["constant"] += 1
            else:
                check(norm>0 and norm&(norm-1)==0, "odd support in norm")
                counts["dyadic"] += 1
    return counts


def labels(b,m,n):
    # Each prime ideal in (zeta-b) has residue field F_q. Match the
    # actual local power by a discrete logarithm relative to b modulo q.
    factors = [(int(p),int(e)) for p,e in fmpz(n).factor()]
    check(prod(q**e for q,e in factors)==n and all(fmpz(q).is_prime() for q,_ in factors),
          "incomplete factorization")
    logs = []
    for q,e in factors:
        table = {pow(b,j,q):j for j in range(m)}
        check(len(table)==m and (q-1)%m==0 and pow(b,m,q)==1,"bad order")
        logs.append((q,e,table))
    return logs


def character(a,m,logs):
    return sum(e*lookup[pow(a,(q-1)//m,q)] for q,e,lookup in logs) % m


def factored_controls():
    counts = Counter()
    by_class = {}
    for s, stop in [(2,64),(3,48),(4,20),(5,2)]:
        m = 1<<s
        for j in range(1,stop+1):
            b = j<<(s+2)
            n = b**(m//2)+1
            logs = labels(b,m,n)
            counts["inputs"] += 1
            counts["composite"] += len(logs)>1 or logs[0][1]>1
            counts["repeated"] += any(e>1 for q,e,_ in logs)
            # Signed roots and their differences, plus rational primes of b.
            roots = [pow(b,k,n) for k in range(m)]
            witnesses = {1-x for x in roots[1:]}
            witnesses.update(b-x for x in roots[3::2])
            witnesses.update(int(p) for p,_ in fmpz(b).factor())
            for a in witnesses:
                check(gcd(a,n)==1 and character(a,m,logs)==0,"nontrivial dyadic symbol")
                counts["trivial"] += 1
                counts["local_nontrivial"] += any(pow(a,(q-1)//m,q)!=1 for q,_,_ in logs)
                counts["power_mismatch"] += pow(a,(n-1)//m,n)!=1
            for p in SUPPORT:
                if n%p==0:
                    continue
                key = (s,p,b%p)
                code = character(p,m,logs)
                if key in by_class:
                    check(by_class[key]==code,"symbol depends on more than b mod p")
                    counts["same_class"] += 1
                by_class[key] = code
                counts["nonzero_codes"] += code!=0
    check(counts["power_mismatch"] and counts["local_nontrivial"],"missing decoys")
    return counts


def paired_controls():
    # Every index t in these examples gives a Proth candidate
    # (t*2^80)^D+1, t odd, t<2^80 and 3 not dividing t.
    rows = []
    for s in (2,3,4,5):
        m = 1<<s
        trial = [p for p in SMALL if p%m==1]
        found = 0
        for offset in range(1,1000,2):
            t = (1<<72)+offset
            if t%3==0:
                continue
            b = t<<80
            n = b**(m//2)+1
            if any(n%p==0 for p in trial) or fmpz(n).is_probable_prime():
                continue
            for j in range(1,20000):
                other = t+2*MODULUS*j
                base = other<<80
                candidate = base**(m//2)+1
                if any(candidate%p==0 for p in trial):
                    continue
                if not fmpz(candidate).is_probable_prime():
                    continue
                check(other<1<<80 and n%12==candidate%12==5,"incorrect Proth case")
                check(pow(3,(n-1)//2,n)!=n-1 and pow(3,(candidate-1)//2,candidate)==candidate-1,
                      "independent Proth mismatch")
                check(all(n%p and candidate%p for p in SMALL),"small divisor")
                check((base-b)%(MODULUS<<81)==0 and (candidate-n)%MODULUS==0,"local mismatch")
                check(len(str(n))==len(str(candidate)) and str(n)[:8]==str(candidate)[:8],
                      "size mismatch")
                rows.append(dict(s=s, composite_t=t, prime_t=other, digits=len(str(n)),
                                 leading=str(n)[:8]))
                found += 1
                break
            if found==3:
                break
        check(found==3,"missing pairs")
    return rows


def prior_factors():
    # Verify post-44-bit proper divisors of the first sixteen-axis family.
    data = json.loads((QUARTETS/"odds/result.json").read_bytes())["quartets"]
    ledger = gzip.decompress((QUARTETS/"through44-factors.u32le.gz").read_bytes())
    prior = json.loads((QUARTETS/"through44-summary.json").read_bytes())["result"]
    check(prior["factor_sha256"]==sha256(ledger).hexdigest() and
          prior["axes"][:16]==data["axes"],"changed sieve")
    records = {int(k):values[:] for k,values in data["new_exclusions"].items()}
    rank_zero = json.loads((QUARTETS/"tf/cuda/summary.json").read_bytes())
    extra = json.loads((QUARTETS/"tf/next/summary.json").read_bytes())["candidates"]
    records[0] = [rank_zero["factor"]]
    for row in extra:
        if row.get("factor"):
            records[row["rank"]] = [row["factor"]]
    m = 1<<23
    d = m//2
    total = Counter()
    projected = Counter()
    local = Counter()
    for indices in combinations(range(16),4):
        rank = sum(comb(i,j) for j,i in enumerate(indices,1))
        if rank not in records:
            continue
        check(struct.unpack_from("<I",ledger,4*rank)[0]==0,"prior sieve hit")
        b = prod(data["axes"][j] for j in indices)
        check(b%(1<<40)==0 and b>1<<79,"wrong family")
        total["candidates"] += 1
        for q in records[rank]:
            check(q>1<<44 and fmpz(q).is_prime() and pow(b,d,q)==q-1,"bad factor")
            e,rem = divmod(pow(b,d,m*(q-1)),m)
            check(not rem and (q-1)%m==0,"noninteger exponent")
            w = dict(plus=b+1,minus=b-1,spin=b-b**3,phi3=b*b+b+1,base2=2)
            total["factors"] += 1
            for key,a in w.items():
                check(a%q,"nonunit")
                local[key] += pow(a,(q-1)//m,q)!=1
                projected[key] += pow(a,e,q)!=1
    check(total["candidates"]==len(records),"rank outside ledger")
    return dict(checked=total, nontrivial_local=local, power_mismatches=projected)


if __name__=="__main__":
    check(sys.argv[1:] in ([],["--record"]),"use --record or no arguments")
    result = dict(norms=cyclotomic_controls(),symbols=factored_controls(),
                  pairs=paired_controls(),full=prior_factors(),limits=degree_limits())
    path = HERE/"result.json"
    if sys.argv[1:]:
        with path.open("x") as out:
            json.dump(result,out,indent=2)
            out.write("\n")
    check(json.loads(path.read_bytes())==result,"changed controls")
    print(result["norms"],result["symbols"],len(result["pairs"]),result["full"])
