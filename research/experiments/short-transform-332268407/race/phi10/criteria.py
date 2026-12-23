"""Apply the second descent from the project README to the paired ledgers."""
from decimal import Decimal, localcontext
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from math import comb, gcd, prod
from pathlib import Path
import gzip
import json
import sys

import numpy as np

from descent import certificate, check, obstruction_indices, odd, prime_factors
from packed import M, Q, bound

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(Path.home()/"Projects/eff-prime-search"))
from gfn_quartets import SIZE, axes, candidate


def norm_controls():
    # Check the small-norm descent and its terminal cases independently.
    solutions = 0
    for k in range(3,50,2):  # k=t^2+t+1 is odd
        for h in range(3,512,2):
            for j in range(1,h):
                c = h*h-k*h*j+j*j
                if abs(c)>=k-2:
                    continue
                a,b,n = h,j,1
                while b:
                    a,b = b,k*b-a
                    check(0<=b<a and a*a-k*a*b+b*b==c, "quadratic descent")
                    n += 1
                check(c==a*a and (n==2 or (n>=4 and h>=(k-1)**3)), "Lucas branch")
                solutions += 1
    for sign in (-1,1):
        for z in range(-500,501):
            k = z*z-sign*z+1
            if k < 3:
                continue
            factor = z**3-2*sign*z*z+3*z-3*sign
            check(factor%2 and z*z*factor == (k*k-2)*z-sign*(k-1), "two-adic valuation")
    return solutions


def controls():
    # The new size condition admits these examples, the earlier one excludes them.
    # Confirm each via an independent Pocklington certificate using factors of X+sign.
    examples = []
    for sign,x,aux in [(-1,9216,41),(-1,38912,5),(-1,573440,17),(1,13312,1),(1,30720,1)]:
        h = odd(x)
        check(64*h**5 <= x*x < 25*h**7, "threshold example")
        n = x*(x+sign)*(x*x+1)+1
        known = prime_factors(x)+prime_factors(x+sign)+prime_factors(aux)
        check((n-1)%prod(known)==0 and prod(known)**2>n, "Pocklington threshold")
        other = certificate(n,known,257)
        primes = sorted(set(prime_factors(h)))
        d = prod(primes)
        for a in range(2,256):
            w = pow(a,(n-1)//(2*d),n)
            if pow(w,d,n)!=n-1:
                continue
            if gcd(n,prod(pow(w,d//p,n)+1 for p in primes))==1:
                break
        else:
            raise ValueError("no shared witness")
        examples.append(dict(sign=sign,x=x,n=n,known=known,pocklington=other,
                             shared_base=a,radical=d,residue=w))
    return examples


def limits(power):
    # B=2^s d, X=B^M, h=d^M. Compare (2^(2s)/d^power)^M with 64 or 25.
    # A gap of 1/250000 above 1 suffices for either, by eight binomial terms
    # beyond the constant. Detect any tuple in the narrow undecided interval.
    unit = 250000
    check(sum(Fraction(comb(M,j),unit**j) for j in range(9))>64, "binomial lower bound")
    def maximum(s,margin):
        lo,hi = 0,1<<40
        while hi>lo+1:
            mid = (hi+lo)//2
            if (unit+margin)*mid**power <= unit << (2*s):
                lo = mid
            else:
                hi = mid
        return lo
    return tuple(np.array([maximum(s,margin) for s in range(73)],dtype=np.int64)
                 for margin in (1,0))


def read_ledger(report,form):
    data = gzip.decompress((HERE/f"paired/phi{form}.u32le.gz").read_bytes())
    check(sha256(data).hexdigest()==report["results"][str(form)]["sha256"],"ledger hash")
    entries = np.frombuffer(data,dtype="<u4")
    check(len(entries)==SIZE and np.count_nonzero(entries)==report["results"][str(form)]["excluded"],
          "ledger count")
    return entries


def classify(values,ledger):
    lower,upper = limits(3)
    old_lower,old_upper = limits(5)
    components = [odd(x) for x in values]
    shifts = [(x&-x).bit_length()-1 for x in values]
    check(len(set(components))==len(values) and max(components)<1024 and max(shifts)<=18,
          "quartet shape")
    triples = [(components[i]*components[j]*components[k],shifts[i]+shifts[j]+shifts[k])
               for k in range(2,len(values)) for j in range(1,k) for i in range(j)]
    products, exponents = np.array(triples,dtype=np.int64).T
    counts = [0,0,0,0]
    for l in range(3,len(values)):
        length = comb(l,3)
        d = components[l]*products[:length]
        s = shifts[l]+exponents[:length]
        alive = ledger[comb(l,4):comb(l+1,4)]==0
        for i,(low,high) in enumerate(((old_lower,old_upper),(lower,upper))):
            accepted = d<=low[s]
            check(np.array_equal(accepted,d<=high[s]),"inspect ambiguous size")
            counts[2*i] += int(accepted.sum())
            counts[2*i+1] += int((accepted & alive).sum())
    return dict(previous=counts[0],previous_unresolved=counts[1],
                current=counts[2],current_unresolved=counts[3])


def packed_rows(values,ledger):
    rows = []
    for l in range(3,len(values)):
        if 2*bound(prod(values[:3])*values[l],M)>=Q:
            break
        for i,j,k in combinations(range(l),3):
            b = values[i]*values[j]*values[k]*values[l]
            if 2*bound(b,M)<Q:
                r = i+comb(j,2)+comb(k,3)+comb(l,4)
                rows.append((b,r,int(ledger[r])))
    return sorted(rows)


def schedule(values,form,r):
    row = candidate(values,r)
    b = row["B"]
    primes = sorted(odd(values[i]) for i in row["indices"])
    d = prod(primes)
    a = (b&-b).bit_length()-1
    check(b==d<<a and prime_factors(d)==primes, "factorization")
    if form==10 and d>limits(3)[0][a]:
        sieve = obstruction_indices(b,M)
        check(sieve["proved_empty"], "nonempty obstruction set")
        row["obstruction_sieve"] = sieve["stages"]
    for w in range(3,256,2):
        if prime_factors(w)!=[w]:
            continue
        x = pow(b,M,w)
        rem = ((x-1)*x*(x*x+1)+1 if form==10 else x**4-x*x+1)%w
        if pow(rem,(w-1)//2,w)==w-1:
            break
    else:
        raise ValueError("no Jacobi witness")
    # Exponent (N-1)/(2d). The correction to log2(B^(4M)/(2d)) is < 2^(-M+2).
    with localcontext() as ctx:
        ctx.prec = 70
        estimate = (4*M*Decimal(b).ln()-Decimal(2*d).ln())/Decimal(2).ln()
        check(Decimal("1e-45")<estimate%1<1-Decimal("1e-45"),"ambiguous exponent")
        squares = int(estimate)
    plain = (a*M if form==10 else 2*a*M)-1
    return dict(**row,form=form,v2=a,odd_part=d,primes=primes,witness=w,
                n_mod_witness=rem,main_squares=squares,plain_suffix=plain,
                mixed_prefix=squares-plain)


def evaluate():
    report = json.loads((HERE/"paired/summary.json").read_bytes())["result"]
    values = axes()
    check(report["axes"]==values and report["m"]==M and report["per_form"]==SIZE,"data set")
    tenth = read_ledger(report,10)
    twelfth = read_ledger(report,12)
    rows = packed_rows(values,tenth)
    surviving = [r for b,r,t in rows if not t]
    return dict(norm_cases=norm_controls(),examples=controls(),counts=classify(values,tenth),
                m=M,packed_count=len(rows),packed_survivors=surviving,
                phi10=schedule(values,10,surviving[0]),
                phi12=schedule(values,12,int(np.flatnonzero(twelfth==0)[0])))


if __name__=="__main__":
    check(sys.argv[1:] in ([],["--record"]), "usage: criteria.py [--record]")
    result = evaluate()
    output = HERE/"criteria.json"
    if sys.argv[1:]:
        with output.open("x") as f:
            json.dump(result,f,indent=2)
            f.write("\n")
    check(json.loads(output.read_bytes())==result, "criteria replay mismatch")
    print(result["counts"],result["packed_count"],len(result["packed_survivors"]))
    print(result["phi10"],result["phi12"])
