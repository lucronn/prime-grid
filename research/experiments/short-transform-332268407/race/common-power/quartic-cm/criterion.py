"""A deterministic x-coordinate test for a quartic norm family."""
from collections import Counter
import json
from math import gcd
from pathlib import Path
import sys

from flint import fmpz

K = 83_048_208
LENGTH = 1 << 27
INF = (1,0)
BASE = (4,1)


def require(condition,message):
    if not condition:
        raise ArithmeticError(message)


def parameter(j):
    return 65*(6*j+1)


def inputs(k,j):
    u = parameter(j)
    d = 1 << k
    c = 1+u*d
    n = c**4+2*c*c*d*d+4*d**4
    return u,d,c,n


def double(point,n):
    x,z = point
    g = x*(x-2*z)%n
    b = z*(x+z)%n
    return g*(g+4*b)%n,4*b*(g+b)%n


def addition_polynomial(left,right,n):
    """The roots are the two possible abscissas at the sum and difference."""
    x,z = left
    y,w = right
    cross = (x*w+y*z)%n
    top = x*y%n
    bottom = z*w%n
    return ((x*w-y*z)**2%n,2*(top*cross+2*bottom**2)%n,
            (top*top-4*bottom*cross)%n)


class ProperFactor(Exception):
    pass


def short_multiple(scalar,point,n):
    if point[1]==0:
        return INF
    common = gcd(point[1],n)
    if common>1:
        raise ProperFactor(common)
    x = point[0]*pow(point[1],-1,n)%n
    left = x,1
    right = double(left,n)
    for bit in bin(scalar)[3:]:
        a,b,_ = addition_polynomial(left,right,n)
        mid = (b-a*x)%n,a
        if bit=="1":
            left,right = mid,double(right,n)
        else:
            left,right = double(left,n),mid
    return left


def common_powers(k,n):
    value = BASE
    for _ in range(k):
        value = double(value,n)
    middle = value
    for _ in range(k-1):
        value = double(value,n)
    return middle,value,double(value,n)


def translate(q,c,d,n):
    """Abscissa of rho(Q) + (-w,0), with w=c²/(2d²) kept projective."""
    x,z = q
    return c*c*(2*z-x)%n,2*d*d*(x+z)%n


def test(k,j):
    require(k>=12 and k%12==0 and j>=0, "family parameters")
    u,d,c,n = inputs(k,j)
    require(d > 32*(u*u+3)**2, "norm separation")
    require(n%3==1 and n%5==2 and n%13==7, "witness conditions")
    v,b,q = common_powers(k,n)
    try:
        left = short_multiple(u,v,n)
        right = short_multiple(u*u,b,n)
    except ProperFactor as factor:
        divisor = factor.args[0]
        require(1<divisor<n and n%divisor==0,"invalid factor")
        return "factor"
    a,t,s = addition_polynomial(left,right,n)
    x,z = translate(q,c,d,n)
    return "prime" if (a*x*x-t*x*z+s*z*z)%n==0 else "composite"


def controls():
    results = []
    for k,first,count in ((36,0,4),(48,0,10),(60,0,29),(72,0,140),
                          (84,0,160),(96,170,115)):
        outcomes = Counter()
        successes = []
        for j in range(first,first+count):
            u,d,c,n = inputs(k,j)
            if d <= 32*(u*u+3)**2:
                continue
            status = test(k,j)
            outcomes[status] += 1
            independent = bool(fmpz(n).is_prime())
            require(independent==(status=="prime"), f"disagreement at {k},{j}")
            if independent:
                successes.append(j)
        results.append(dict(k=k,first=first,stop=first+count,counts=dict(outcomes),hits=successes))
    return results


if __name__=="__main__":
    report = controls()
    path = Path(__file__).with_suffix(".json")
    if sys.argv[1:]==["--record"]:
        with path.open("x") as stream:
            json.dump(report,stream,indent=2)
            stream.write("\n")
    require(json.loads(path.read_text())==report,"control record changed")
    print(report)
