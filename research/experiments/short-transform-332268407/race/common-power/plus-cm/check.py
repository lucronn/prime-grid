"""Strong CM test on the all-plus words. Use --record once."""
from collections import Counter
import json
from math import gcd, isqrt
from pathlib import Path
import sys

from flint import fmpz

P = (2, 4)
START = 166_096_404


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def words(last):
    a,b,c,d = 1,1,1,1
    C,D = 1,1
    for h in range(last+1):
        require(a == (C-D)**2+D**2, "word coordinate")
        require(C*C-C*D+2*D*D == (2 << h), "Lucas norm")
        N = (8 << (2*h))-a*a
        require(N == C**4 + 2*C*C*D*D + 4*D**4, "quartic")
        if h >= 2:
            yield h,C,D,N
        for _ in range(2):
            a,b,c,d = a+2*d,a-2*d,b,c
        C,D = C-2*D,C


def params(C,D,N):
    eta = 1 if (C*C+D*D)%3 == 1 else -1
    a,b = eta*C*C,-2*eta*D*D
    require((a+b)%3==1 and a%2==1 and b%2==0, "primary unit")
    require(a*a-a*b+b*b == N, "CM norm")
    A,B = (a-1)//2,b//2
    order = N+1-2*a+b
    require(order == 4*(A*A-A*B+B*B), "witness norm")
    require(order%24==12, "forced factors")
    return A,B,order


class Factor(Exception):
    pass


def add(left,right,n):
    if left is None:
        return right
    if right is None:
        return left
    x,y = left
    z,t = right
    if x==z:
        if (y+t)%n==0:
            return None
        if y!=t:
            raise Factor(gcd(y-t,n))
        numerator, denominator = 3*x*x,2*y
    else:
        numerator, denominator = t-y,z-x
    try:
        slope = numerator*pow(denominator,-1,n)%n
    except ValueError:
        raise Factor(gcd(denominator,n))
    r = (slope*slope-x-z)%n
    return r,(slope*(x-r)-y)%n


def simultaneous(A,B,w,n):
    L = (2,(4 if A>=0 else -4)%n)
    R = (2*w%n,(4 if B>=0 else -4)%n)
    table = [None,L,R,add(L,R,n)]
    a,b = abs(A),abs(B)
    point = None
    for j in reversed(range(max(a,b).bit_length())):
        point = add(point,point,n)
        digit = ((a>>j)&1) + 2*((b>>j)&1)
        point = add(point,table[digit],n)
    return point


def multiply(k,point,n):
    result = None
    for bit in bin(k)[2:]:
        result = add(result,result,n)
        if bit=="1":
            result = add(result,point,n)
    return result


def test(C,D,A,B,n):
    w = C*C*pow(2*D*D,-1,n)%n
    require((w*w+w+1)%n==0, "wrong cubic root")
    require((2*A+1+2*B*w)%n==0, "wrong orientation")
    try:
        value = simultaneous(A,B,w,n)
    except Factor as err:
        q = err.args[0]
        require(1<q<n and n%q==0, "invalid gcd")
        return "factor"
    return "pass" if value==(n-2,0) else "mismatch"


def certificate(n,order):
    # Restrict factorization to tiny example orders, avoiding large cofactors.
    ell = int(fmpz(order).factor()[-1][0])
    if ell <= (isqrt(isqrt(n))+2)**2:
        return None
    require(fmpz(ell).is_prime() and order%ell==0, "bad prime factor")
    point = multiply(order//ell,P,n)
    if point is None:
        return None
    require(multiply(ell,point,n) is None, "point order")
    return dict(n=n,order=order,ell=ell,cofactor=order//ell,point=list(point))


def controls():
    counts = Counter()
    certificates = []
    common = 0
    gcd_bits = []
    prime_heights = []
    local = Counter()
    for h,C,D,n in words(1000):
        A,B,order = params(C,D,n)
        common = gcd(common,order)
        g = gcd(A,B)
        gcd_bits.append((g.bit_length(),h))
        eta = 1 if A>=0 else -1
        # If C=+/-1 and eta=1, A is zero. The sign choice above remains valid.
        require(gcd(C*C-eta,D)==gcd((2 << h)-eta,D), "scalar content")
        if n%7==0:
            local[test(C,D,A,B,7)] += 1
        if h>180:
            continue
        outcome = test(C,D,A,B,n)
        counts[outcome] += 1
        prime = bool(fmpz(n).is_prime())
        if prime:
            prime_heights.append(h)
            require(outcome=="pass", "prime rejected")
            require(multiply(order,P,n) is None, "wrong annihilator")
            if n < 11_000:
                cardinality = 1
                for x in range(n):
                    z = (x**3+8)%n
                    cardinality += 1 if z==0 else 2*(pow(z,(n-1)//2,n)==1)
                require(cardinality==order, "wrong point count")
        if h<=16 and outcome=="pass":
            entry = certificate(n,order)
            if entry:
                certificates.append(dict(h=h,**entry))
    require(common==12, "order content")
    require(counts["pass"]==len(prime_heights), "sample pseudoprime")
    return dict(outcomes=dict(counts),prime_heights=prime_heights,
                certificates=certificates,local_at_7=dict(local),
                order_gcd=common,sample_max_content_bits_and_height=list(max(gcd_bits)),
                content_one=sum(bits==1 for bits,h in gcd_bits))


def size():
    require(gcd(31073,2704)==1 and 31073>2**14, "height at 4P")
    require(288*16 < 2**13, "local height bound")
    require(5*(42-13)>3*48, "canonical height")
    return dict(h=START, additive_steps=START-1,
                generic_x_multiplications=2*START-2,
                point_exact_multiplications_with_budget_2_pow_40=2*START-43)


if __name__ == "__main__":
    require(sys.argv[1:] in ([],["--record"]), "use --record or no arguments")
    data = dict(controls=controls(),bounds=size())
    path = Path(__file__).with_name("result.json")
    if sys.argv[1:]:
        with path.open("x") as output:
            json.dump(data,output,indent=2)
            output.write("\n")
    require(json.loads(path.read_bytes())==data, "record changed")
    print(data)
