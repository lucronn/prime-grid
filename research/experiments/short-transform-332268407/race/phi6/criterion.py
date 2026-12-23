"""A two-residue, deterministic primality test for N=2^(2m)-2^m+1.

Write Q=2^m. For even m with 5 not dividing m, the Jacobi symbol
(11/N) = (N/11) = -1. Thus N prime implies 11^((N-1)/2) = -1 mod N.
Conversely that congruence forces 2^m to divide the order of 11 at each
prime divisor of N, because (N-1)/2=2^(m-1)*(2^m-1). Each prime divisor
is then at least Q+1, larger than sqrt(N). With X_j = 11^(2^j) mod N,
the congruence is equivalent to X_(2m-1) + X_(m-1) = 0 mod N.

The trial-factor rule below uses m=2^a*3^b, a>=1. A prime q|N is not 2
or 3. It divides 2^(3m)+1 but does not divide 2^m+1. Consequently ord_q(2)
divides 6m and divides neither 3m nor 2m, so equals 6m. For 4|m this
forces q=1 mod 8, making 2 a square, so (q-1)/(6m) is even.
"""
from decimal import Decimal, localcontext
from math import isqrt


def require(ok, why):
    if not ok:
        raise ValueError(why)


def digits(m):
    with localcontext() as ctx:
        ctx.prec = 62
        d = 2*m*Decimal(2).log10()
        # For m>=256 the subtracted term changes log10 by less than 10^-76.
        require(m>=256 and Decimal("1e-40") < d-int(d) < 1-Decimal("1e-40"),
                "ambiguous digit count")
        return int(d)+1


def family():
    low = 166_096_404
    high = ((1<<31)-1)//6
    require(digits(low-1)<100_000_000<=digits(low),"wrong minimum m")
    rows = []
    a = 1
    while 2**a<=high:
        b = 0
        m = 2**a
        while m<=high:
            if m>=low:
                r = pow(2,m,11)
                v = (r*r-r+1)%11
                require(m%2==0 and m%5 and pow(v,5,11)==10, "bad Jacobi base")
                rows.append(dict(m=m,a=a,b=b,digits=digits(m),order=6*m,
                                 k_step=2 if m%4==0 else 1,
                                 first_index=m-1,final_index=2*m-1))
            m *= 3
            b += 1
        a += 1
    rows.sort(key=lambda r:r["m"])
    require(len(rows)==len({r["m"] for r in rows})==20,"unexpected family")
    return rows


def factor_test(m,q):
    r = pow(2,m,q)
    return (r*r-r+1)%q == 0


def algebraic_split():
    # For m=2u with u odd, t=2^u, d=2^((u+1)/2) has d²=2t.
    # (t²+t+1)²−2t(t+1)² = t⁴−t²+1. Work with coefficients throughout.
    def square(a):
        out = [0]*(2*len(a)-1)
        for i,x in enumerate(a):
            for j,y in enumerate(a):
                out[i+j] += x*y
        return out

    poly = square([1,1,1])
    for i,term in enumerate(square([1,1]),1):
        poly[i] -= 2*term
    require(poly==[1,0,-1,0,1],"bad split")
    u = 3**17
    require(2*u==258280326 and u%2==1,"bad index")
    # For u>=5, 1<smaller factor<larger factor<2 t².
    return dict(m=2*u,u=u,half_exponent=(u+1)//2,product_coefficients=poly,
                factor_digit_upper_bound=digits(u)+1)


def mirror(m):
    """Exact implementation for small controls. The large GPU work is a factor sieve."""
    require(m>=2 and m%2==0 and m%5, "base 11 needs even m coprime to 5")
    q = 1<<m
    n = q*q-q+1
    x = 11%n
    for _ in range(m-1):
        x = x*x%n
    first = x
    for _ in range(m):
        x = x*x%n
    return (first+x)%n == 0


def controls():
    residues = [(pow(2,m,11)**2-pow(2,m,11)+1)%11 for m in (2,4,6,8)]
    require(all(pow(x,5,11)==10 for x in residues),"Jacobi condition failed")
    small = []
    for m in range(2,32,2):
        if not m%5:
            continue
        q = 1<<m
        n = q*q-q+1
        # Trial division, with the expectation independent of the mirror test.
        divisor = next((d for d in range(3,isqrt(n)+1,2) if n%d==0),None)
        hit = mirror(m)
        require(hit==(divisor is None) and hit==(pow(11,(n-1)//2,n)==n-1),
                f"control mismatch for m={m}")
        small.append(dict(m=m,N=n,prime=hit,divisor=divisor))
    require(any(x["prime"] for x in small) and not all(x["prime"] for x in small),
            "missing positive or negative controls")
    return dict(legendre_inputs=residues,controls=small)


if __name__=="__main__":
    import json
    print(json.dumps(dict(**controls(),candidates=family()),indent=2))
