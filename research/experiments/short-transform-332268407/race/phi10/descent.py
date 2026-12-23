"""Independent finite controls for the order criterion in PROOF.md."""

from hashlib import sha256
from math import gcd, isqrt, prod
from pathlib import Path
import json
import re
import sys

HERE = Path(__file__).resolve().parent
LIMIT = 2048


def check(condition, message):
    if not condition:
        raise ValueError(message)


def odd(x):
    return x // (x & -x)


def phi10(x):
    value = x**4-x**3+x*x-x+1
    check(value*(x+1) == x**5+1 and value-1 == x*(x-1)*(x*x+1), "polynomial")
    return value


def descent(x, u):
    """Recover the terminal axis, signed parameter and original recurrence index."""
    n = phi10(x)
    quotient, rem = divmod(n, x*u+1)
    check(0 < u < x and not rem and quotient % x == 1, "improper factorization")
    v = (quotient-1)//x
    k, rem = divmod(u+v+1, x)
    check(u <= v and not rem and u*v == x*x-x+1-k and k >= 3, "product and sum")
    a,b = x,u
    swaps = 0
    while a and b:
        check(a*a+b*b-k*a*b-a+b+1-k == 0, "conic equality")
        check((a > b) == (swaps % 2 == 0), "alternating descent")
        if a > b:
            a = k*b+1-a
            check(0 <= a < b, "x swap")
        else:
            b = k*a-1-b
            check(0 <= b < a, "y swap")
        swaps += 1
    t = b-a
    check(k == t*t+t+1 and (t >= 1 or t <= -2), "terminal axis")
    return t, swaps+1


def recurrence(t, length):
    k = t*t+t+1
    values = [0,t]
    for j in range(2,length+1):
        v = k*values[-1]-values[-2]+(-1)**j
        check(abs(values[-1]) < abs(v) < k**j and v*t > 0, "growth")
        values.append(v)
    return values


def exhaust():
    # Enumerate integer factors independently of the conic and the recurrence.
    found = {}
    for x in range(2,LIMIT+1):
        n = phi10(x)
        for u in range(1,x):
            if n % (u*x+1) == 0:
                found[x,u] = descent(x,u)
    # The magnitude grows from |t|, so any missing parameter exceeds the bound.
    generated = {}
    for t in range(-LIMIT,LIMIT+1):
        if t in (-1,0):
            continue
        values = recurrence(t,12)
        check(abs(values[-1]) > LIMIT, "sequence truncated too early")
        for j in range(2 if t > 0 else 3,len(values),2):
            x,u = abs(values[j]),abs(values[j-1])
            if x > LIMIT:
                break
            generated[x,u] = t,j
    check(found == generated, "descent differs from exhaustive trial division")
    powers = [x for x,u in found if odd(x) == 1]
    check(powers == [4] and all(x == 4 or (3*odd(x))**6 > x for x,u in found),
          "unexpected exceptional value")
    return dict(max_x=LIMIT, trial_positions=LIMIT*(LIMIT-1)//2,
                pairs=[[x,u,*found[x,u]] for x,u in sorted(found)], powers_of_two=powers)


def lucas(k, length):
    left = [0,1]
    traces = [2,k]
    for values in (left,traces):
        for _ in range(2,length+1):
            values.append(k*values[-1]-values[-2])
    return left,traces


def check_identities():
    count = 0
    for t in range(-64,65):
        if t in (-1,0):
            continue
        k = t*t+t+1
        values = recurrence(t,129)
        left,traces = lucas(k,129)
        triple,other = lucas(k**3-3*k,129)
        check(traces[3] == k**3-3*k and traces[3] % 4 == 2, "triple parameter")
        for n in range(1,65):
            delta = left[n+1]-left[n]
            check(values[2*n] == left[n]*(values[n+1]-values[n-1]), "even index")
            check(values[2*n+1] == delta*(values[n+1]+values[n]), "odd index")
            check(left[n] >= (k-1)**(n-1) and delta >= (k-1)**n, "Lucas growth")
            check((left[n]%2==0) == (n%3==0), "L parity")
            check((delta%2==0) == ((2*n+1)%3==0), "D parity")
            check((triple[n] & -triple[n]) == (n & -n) and other[n]%4 == 2, "LTE check")
            if n%3 == 0:
                check(left[n] == left[3]*triple[n//3], "L decomposition")
            if (2*n+1)%3 == 0:
                half = ((2*n+1)//3-1)//2
                check(delta == (k-1)*(triple[half+1]-triple[half]), "D decomposition")
            j = 2*n if t > 0 else 2*n+1
            x,u = abs(values[j]),abs(values[j-1])
            check(x > u and (3*odd(x))**6 > x and phi10(x) % (u*x+1) == 0,
                  "factorization or odd part")
            count += 1
    return count


def prime_factors(n):
    """Complete factorization by trial division, including multiplicity."""
    factors = []
    d = 2
    while d*d <= n:
        while n%d == 0:
            factors.append(d)
            n //= d
        d = 3 if d == 2 else d+2
    if n > 1:
        factors.append(n)
    return factors


def power_controls():
    result = []
    for m in range(1,13):
        x = 1 << m
        n = phi10(x)
        f = next((d for d in range(3,isqrt(n)+1,2) if n%d == 0), None)
        # Direct enumeration verifies the Jacobi sign without using the Euler test.
        factors = prime_factors(n)
        check(prod(factors) == n and (len(factors)==1) == (f is None), "trial division")
        def jacobi(a):
            symbols = [pow(a,(p-1)//2,p) for p in factors]
            return prod(-1 if s==p-1 else s for s,p in zip(symbols,factors))
        bases = [a for a in range(2,66) if jacobi(a) == -1]
        check(bases, "empty witness control")
        passed = []
        for a in bases:
            lhs = pow(a,(n-1)//2,n)
            powers = [pow(a,1 << (j*m-1),n) for j in range(1,5)]
            a1,a2,a3,a4 = powers
            check((lhs+1)*a1*a3%n == (a4*a2+a3*a1)%n, "short sum")
            if lhs == n-1:
                passed.append(a)
        if m==2:
            check(f==5 and 32 in passed, "missing small pseudoprime")
        else:
            check(passed == (bases if f is None else []), "Euler criterion")
        result.append(dict(m=m, n=n, factor=f, tested=len(bases), passed=len(passed)))
    return result


def certificate(n, primes, start):
    """Produce one order witness per distinct prime divisor of a known part."""
    answer = {}
    for p in sorted(set(primes)):
        check((n-1)%p == 0, "order outside N-1")
        a = next((a for a in range(start,start+200) if pow(a,n-1,n)==1
                  and gcd(pow(a,(n-1)//p,n)-1,n)==1), None)
        check(a is not None, "missing order witness")
        answer[str(p)] = a
    return answer


def general_controls():
    positive = []
    # X-1 factors directly for the first four cases. In the fifth,
    # X=B^10, so split X-1 at B^5-1 and B^5+1 before trial division.
    for base,degree,r in [(3<<22,1,5),(5<<30,1,13),(7<<28,1,5),
                          (33<<40,1,5),(1536,10,41)]:
        x = base**degree
        n = phi10(x)
        check((3*odd(x))**6 <= x and odd(x)>1,"outside generalized bound")
        xf = prime_factors(base)*degree
        if degree==1:
            other = prime_factors(x-1)
        else:
            parts = [base-1,base+1,(base**5-1)//(base-1),phi10(base)]
            other = [p for part in parts for p in prime_factors(part)]
        checked = xf+other+prime_factors(r)
        known = prod(checked)
        check(prod(xf)==x and prod(other)==x-1 and known*known>n and (n-1)%known==0,
              "independent Pocklington bound")
        positive.append(dict(base=base,degree=degree,x=x,n=n,
                             criterion=certificate(n,xf,2),pocklington=certificate(n,checked,257),
                             known_prime_powers=checked))
    return positive


def signed_descent(x, u, sign):
    """Check the short proof independently of the recurrence construction."""
    n = x**4+sign*x**3+x*x+sign*x+1
    v = (n//(u*x+1)-1)//x
    check((u*x+1)*(v*x+1)==n and 0<u<x and u<=v, "signed factorization")
    k,rem = divmod(u+v-sign,x)
    check(rem==0 and 3<=k<=x and k*u<x+u, "signed k")

    def conic(a,b):
        return a*a+b*b-k*a*b+sign*(a-b)+1-k

    a,b = x,u
    check(conic(a,b)==0, "initial conic")
    while a and b:
        before = max(a,b)
        if a>b:
            a = k*b-sign-a
        else:
            b = k*a+sign-b
        check(min(a,b)>=0 and max(a,b)<before and conic(a,b)==0, "signed descent")
    t = (isqrt(4*k-3)-1)//2
    check(t>=1 and k==t*t+t+1 and t+1<x, "terminal k")
    h = odd(x)
    y = x//h
    roots = (t+(1+sign)//2,-t-(1-sign)//2)
    check(all(z*z-sign*z+1==k for z in roots), "quadratic roots")
    for z in roots:
        if (u-z)%y:
            continue
        j = (u-z)//y
        coefficient = h*h-k*h*j+j*j
        rhs = (k*h-2*j)*z-sign*(h-j)
        check(coefficient!=0 and coefficient*y==rhs, "root lift")
        if j==0:
            check(x==k*u-sign and x<=4*h*h, "zero lift")
        check(j!=h, "impossible lift")
    check(any((u-z)%y==0 for z in roots), "missing root")
    check(x==4 or x*x<25*h**7, "small odd part counterexample")
    return t


def signed_controls():
    counts = {}
    for sign in (-1,1):
        pairs = []
        for x in range(2,LIMIT+1):
            n = x**4+sign*x**3+x*x+sign*x+1
            for u in range(1,x):
                if n%(u*x+1)==0:
                    pairs.append([x,u,signed_descent(x,u,sign)])
        counts[str(sign)] = pairs
    # Independent Pocklington certificates for examples admitted by the
    # sharper bound but excluded by the recurrence bound.
    primes = []
    for sign,base,degree,r in [(-1,3<<8,1,5),(-1,21<<15,4,113),
                               (1,7<<10,1,5),(1,7<<8,5,5)]:
        x = base**degree
        n = x**4+sign*x**3+x*x+sign*x+1
        h = odd(x)
        check(x*x>=25*h**7 and x<(3*h)**6, "sharpened example")
        check(n-1==x*(x+sign)*(x*x+1), "signed polynomial")
        if degree==4:
            pieces = [base-1,base+1,base*base+1]
        elif degree==5:
            pieces = [base+1,phi10(base)]
        else:
            pieces = [x+sign]
        xf = prime_factors(base)*degree
        checked = xf+[p for d in pieces for p in prime_factors(d)]+prime_factors(r)
        known = prod(checked)
        check(prod(pieces)==x+sign and prod(xf)==x and (n-1)%known==0
              and known*known>n, "signed Pocklington bound")
        primes.append(dict(sign=sign,base=base,degree=degree,x=x,n=n,
                           criterion=certificate(n,xf,2),pocklington=certificate(n,checked,257),
                           known_prime_powers=checked))
    # Pure powers in the plus branch. Test Euler's criterion against full
    # trial division including a positive control at m=1.
    plus = []
    for m in range(1,13):
        x = 1<<m
        n = (x**5-1)//(x-1)
        factors = prime_factors(n)
        check(prod(factors)==n, "plus control factorization")
        count = 0
        for a in range(2,66):
            symbols = [pow(a,(p-1)//2,p) for p in factors]
            if prod(-1 if s==p-1 else s for s,p in zip(symbols,factors))!=-1:
                continue
            count += 1
            residues = [pow(a,1<<(j*m-1),n) for j in range(1,5)]
            lhs = pow(a,(n-1)//2,n)
            check(lhs==prod(residues)%n and (lhs==n-1)==(len(factors)==1), "plus Euler control")
        check(count>0, "no plus witnesses")
        plus.append(dict(m=m,n=n,factors=factors,tested=count))
    return dict(signed_pairs=counts,prime_examples=primes,plus_power_tests=plus)


def residue_patterns(r,target):
    """Union all t mod r in three period buckets, verifying every cycle."""
    periods = (r-1,r+1,2*r)
    masks = [[False]*p for p in periods]
    for t in range(r):
        k = (t*t+t+1)%r
        character = pow((k*k-4)%r,(r-1)//2,r)
        bucket = {1:0,r-1:1,0:2}[character]
        before,after = 0,(-t)%r
        for i in range(periods[bucket]):
            if before == target:
                masks[bucket][i] = True
            before,after = after,(1-k*after-before)%r
        check((before,after)==(0,(-t)%r), "unverified period")
    return masks


def repeat_bits(mask,width):
    """Repeat one little-endian period at byte boundaries and round up."""
    period = len(mask)
    repeats = 8//gcd(period,8)
    block_bits = period*repeats
    once = sum(1<<j for j,allowed in enumerate(mask) if allowed)
    block = once*(((1<<block_bits)-1)//((1<<period)-1))
    packed = block.to_bytes(block_bits//8,"little")
    return int.from_bytes(packed*((width+block_bits-1)//block_bits),"little")


def apply_patterns(indices,masks,width):
    if isinstance(indices,int):
        allowed = 0
        for mask in masks:
            allowed |= repeat_bits(mask,width)
        indices &= allowed
        if indices.bit_count()>50000:
            return indices
        # Once sparse, use ordinary integer residues to avoid big bitmaps.
        raw = indices.to_bytes((width+7)//8,"little")
        return [8*m.start()+bit for m in re.finditer(b"[^\x00]",raw)
                for bit in range(8) if raw[m.start()] & (1<<bit)]
    return [j for j in indices if any(mask[j%len(mask)] for mask in masks)]


def obstruction_indices(base,degree,sign=-1,limit=509):
    """For X=base**degree, report survivors of W_j(t)=-sign*X."""
    check(base>=2 and degree>0 and sign in (-1,1),"index parameters")
    width = degree*base.bit_length()+1
    indices = (1<<width)-4  # 2 <= j <= degree*bit_length(base)
    stages = []
    for r in range(3,limit+1,2):
        if any(r%p==0 for p in range(3,isqrt(r)+1,2)):
            continue
        target = (-sign*pow(base,degree,r))%r
        if target in (0,1,r-1):
            continue
        indices = apply_patterns(indices,residue_patterns(r,target),width)
        count = indices.bit_count() if isinstance(indices,int) else len(indices)
        stages.append([r,target,count])
        if count==0:
            break
    return dict(base=base,degree=degree,sign=sign,first=2,last=width-1,
                stages=stages,proved_empty=not indices)


def sieve_controls(pairs):
    # Direct modular recurrence against every bit in a non-byte-aligned range.
    width = 513
    tested = 0
    for r in (3,5,7,11,13,17,19,23,29,31):
        expected = [set() for _ in range(r)]
        for t in range(r):
            k = t*t+t+1
            a,b = 0,t
            for j in range(width):
                target = ((-1)**j*a)%r
                expected[target].add(j)
                a,b = b,(k*b-a+(-1)**(j+2))%r
        for target,reference in enumerate(expected):
            masks = residue_patterns(r,target)
            packed = apply_patterns((1<<width)-1,masks,width)
            sparse = apply_patterns(list(range(width)),masks,width)
            check(packed==sparse==sorted(reference),"bit order or periodicity")
            tested += width
    # The sieve must always retain the index of every actual factorization.
    for key,rows in pairs.items():
        sign = int(key)
        for x,u,t in rows:
            a,b = (x,u) if sign==-1 else (u,x)
            k = t*t+t+1
            j = 1
            while a and b:
                if a>b:
                    a = k*b+1-a
                else:
                    b = k*a-1-b
                j += 1
            signed_t = b-a
            check(2<=j<=x.bit_length() and (-1)**j*recurrence(signed_t,j)[j]==-sign*x,
                  "wrong obstruction sign or index")
            for r in (3,5,7,11,13,17,19,23,29,31):
                check(apply_patterns([j],residue_patterns(r,(-sign*x)%r),x.bit_length()+1)==[j],
                      "true obstruction lost")
    return tested


def large_examples():
    results = []
    for base in (912998,927586):
        degree = 1<<22
        row = obstruction_indices(base,degree)
        check(row["proved_empty"],"order condition still requires a factorization check")
        factors = prime_factors(base)
        check(prod(factors)==base,"base factorization")
        rem = phi10(pow(base,degree,19))%19
        check(pow(rem,9,19)==18 and base%2==0,"Jacobi symbol")
        row.update(factors=factors,witness=19,mod19=rem)
        results.append(row)
    return results


def evaluate():
    sharper = signed_controls()
    return dict(exhaustive=exhaust(),recurrence_cases=check_identities(),
                power_tests=power_controls(),general_primes=general_controls(),
                sharper=sharper,bit_checks=sieve_controls(sharper["signed_pairs"]),
                index_sieves=large_examples(),
                proof_sha256=sha256((HERE/"PROOF.md").read_bytes()).hexdigest())


if __name__ == "__main__":
    check(sys.argv[1:] in ([],["--record"]),"usage: descent.py [--record]")
    result = evaluate()
    path = HERE/"descent.json"
    if sys.argv[1:]:
        with path.open("x") as f:
            json.dump(result,f,indent=2)
            f.write("\n")
    check(result==json.loads(path.read_bytes()),"controls changed")
    sharper = result["sharper"]
    print("factor pairs", {k:len(v) for k,v in sharper["signed_pairs"].items()},
          "recurrences",result["recurrence_cases"],
          "Euler controls",sum(r["tested"] for r in result["power_tests"]+sharper["plus_power_tests"]),
          "generalized primes",len(result["general_primes"]+sharper["prime_examples"]))
    print("index checks",result["bit_checks"],"final [r, target, remaining]",
          [(r["base"],r["stages"][-1]) for r in result["index_sieves"]])
