"""Finite-ring controls for the radical obstruction. Use --record once."""
import json
from math import gcd
from pathlib import Path
import sys


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def norm(z):
    a,b = z
    return a*a-a*b+b*b


def mul(x,y,m):
    a,b = x
    c,d = y
    return ((a*c-b*d)%m, (a*d+b*c-b*d)%m)


def power(x,k,m):
    value = (1,0)
    while k:
        if k&1:
            value = mul(value,x,m)
        x = mul(x,x,m)
        k //= 2
    return value


def units(m):
    return {power((1,1),i,m) for i in range(6)}


def check_eight():
    modulus = 8
    values = [(a,b) for a in range(8) for b in range(8) if norm((a,b))%8 == 7]
    for value in values:
        square = mul(value,value,modulus)
        require(square not in units(8) and mul(square,square,8) in units(8), "wrong order")
        require(any(mul(square,u,8)==(5,0) for u in units(8)), "wrong square")
    return len(values)


def check_ratio():
    u = (1,3)
    # u/conjugate(u) = u^2 / norm(u).
    ratio = mul(mul(u,u,27),(pow(norm(u),-1,27),0),27)
    require(power(ratio,6,27) not in units(27), "27 obstruction")
    require(power(ratio,9,27)==(1,0), "ratio order")
    eligible = []
    for p in range(5,38):
        if any(p%d==0 for d in range(2,p)):
            continue
        ratios = set()
        for a in range(p):
            for b in range(p):
                z = (a,b)
                if norm(z)%p:
                    ratios.add(mul(mul(z,z,p),(pow(norm(z),-1,p),0),p))
        target = p - (1 if p%3==1 else -1)
        require(len(ratios)==target, "ratio image")
        allowed = all(power(z,6,p) in units(p) for z in ratios)
        require(allowed == (36%target==0), "single component restriction")
        if allowed:
            eligible.append(p)
    return dict(ratio_at_27=list(ratio), prime_options=eligible)


def constructions():
    for t in range(1,513):
        y = 3*t
        x = y*y
        n = x*x-x+1
        r = (2*x-1)*pow(y,3,n)%n
        require(r*r%n==3, "sqrt(3)")
        a = r-1
        numerator = a*(a**3-8)
        denominator = 4*(a**3+1)
        require(gcd(denominator,n)==1 and (numerator+denominator)%n==0, "order four")
        bad = 3*t*t
        require((bad+1-3*t)*(bad+1+3*t)==bad*bad-bad+1, "algebraic split")
    return 512


if __name__=="__main__":
    require(sys.argv[1:] in ([],["--record"]), "use --record or no arguments")
    data = dict(norm_seven_lifts=check_eight(), ratios=check_ratio(), examples=constructions())
    path = Path(__file__).with_name("result.json")
    if sys.argv[1:]:
        with path.open("x") as f:
            json.dump(data,f,indent=2)
            f.write("\n")
    require(json.loads(path.read_bytes())==data, "record changed")
    print(data)
