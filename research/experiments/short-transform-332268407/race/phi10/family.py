"""Generate prize-sized values of Phi_10(2^m) with m=2^a*5^b."""
from decimal import Decimal, localcontext
from math import isqrt

MINIMUM = 83048202
MAXIMUM = (2**31-1)//10


def check(ok,description):
    if not ok:
        raise ValueError(description)


def digits(m):
    # N/2^(4m) is between 1-2^-m and 1. The lower bound on m and
    # a decimal separation check make this correction immaterial.
    with localcontext() as ctx:
        ctx.prec = 70
        value = 4*m*Decimal(2).log10()
        eps = Decimal("1e-45")
        check(m>=256 and eps<value-int(value)<1-eps,"ambiguous logarithm")
        return int(value)+1


def residue(m,q):
    x = pow(2,m,q)
    return ((((x-1)*x+1)*x-1)*x+1)%q


def prime(n):
    return n>=2 and all(n%r for r in range(2,isqrt(n)+1))


def base(m):
    # By reciprocity (a/N)=(N/a) for odd prime a because N=1 mod 4.
    for a in range(3,256,2):
        if prime(a) and pow(residue(m,a),(a-1)//2,a)==a-1:
            return a
    raise ValueError("witness search exhausted")


def family():
    check(digits(MINIMUM-1)<100_000_000<=digits(MINIMUM),"bad digit floor")
    rows = []
    for a in range(MAXIMUM.bit_length()):
        m,b = 1<<a,0
        while m<=MAXIMUM:
            if m>=MINIMUM:
                rows.append(dict(a=a,b=b,m=m,digits=digits(m),base=base(m),
                                 snapshots=[i*m-1 for i in range(1,5)],
                                 factor5=residue(m,5)==0))
            m *= 5
            b += 1
    rows.sort(key=lambda row:row["m"])
    check(len(rows)==len({row["m"] for row in rows})==17,"family count")
    check(all(row["a"]>=1 and row["factor5"]==(row["a"]==1) for row in rows),
          "exceptional factor")
    return rows


def mirror(m,w,q):
    # Four retained powers from one repeated-square chain.
    x = w%q
    snapshots = []
    for i in range(4*m):
        if (i+1)%m==0:
            snapshots.append(x)
        if i+1<4*m:
            x = x*x%q
    a,b,c,d = snapshots
    return (d*b+c*a)%q==0


def controls():
    tests = []
    for m in range(3,12):
        n = residue(m,1<<(4*m))
        w = base(m)
        exact = prime(n)
        hit = mirror(m,w,n)
        check(hit==exact and hit==(pow(w,(n-1)//2,n)==n-1),"small proof failure")
        tests.append(dict(m=m,n=n,base=w,prime=hit))
    check(0<sum(t["prime"] for t in tests)<len(tests),"controls need both signs")
    check(residue(2,1000)==205 and mirror(2,32,205) and not prime(205),"small exception")
    return tests
