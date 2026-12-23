"""Construct order-eight abscissas and check a trial-prime filter. Run --record once."""
from collections import Counter
import json
from math import isqrt
from pathlib import Path
import sys

from flint import fmpz


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def double(x, n):
    return x*(x**3-8)*pow(4*(x**3+1),-1,n) % n


def example(z, w):
    require(z*z-2*w*w == 1 and z%3 == 0, "Pell condition")
    X = z**4
    n = X*X-X+1
    y = -z*z
    i = pow(y,3,n)
    s = (2*X-1)*i % n
    t = (z**3-z**9) % n
    omega = -X % n
    a = s*i*w*t % n
    c = s*(s-1)*pow(t,-1,n) % n
    b = s*c*pow(a,-1,n) % n
    require(s*s%n == 3 and i*i%n == n-1 and t*t%n == 2, "base radicals")
    require(a*a%n == s*(s-1+omega)%n, "first product")
    require(b*b%n == s*(s-1+omega*omega)%n, "second product")
    require(c*c%n == (s-1+omega)*(s-1+omega*omega)%n, "third product")
    point = (s-1+a+b+c)%n
    require(double(point,n) == s-1 and double(s-1,n) == n-1, "order eight")
    return n,point


def controls():
    z,w = 1,0
    first = []
    for j in range(1,62):
        z,w = 3*z+4*w,2*z+3*w
        if j%2 == 0:
            continue
        n,point = example(z,w)
        if j==13:
            require(n%409==0 and 409%16!=1 and fmpz(409).is_prime(), "order 16 check")
        if j<=25 and fmpz(n).is_prime():
            first.append(dict(j=j,bits=n.bit_length(),x_mod_100000=point%100000))
    return dict(checked=31,prime_hits_through_index_25=first)


def primes(top):
    sieve = bytearray([1])*(top+1)
    for p in range(2,isqrt(top)+1):
        if sieve[p]:
            sieve[p*p::p] = bytes((top-p*p)//p+1)
    return [q for q in range(25,top+1,24) if sieve[q]]


def represented(top):
    values = {}
    for b in range(1,isqrt(top//48)+1):
        for a in range(1,isqrt(top-48*b*b)+1,2):
            v = a*a+48*b*b
            values[v] = (a+4*b)%8 in (1,7)
    return values


def primitive_roots(q):
    for trial in range(2,q):
        root = pow(trial,(q-1)//24,q)
        if pow(root,12,q) == q-1 and pow(root,8,q) != 1:
            return [pow(root,i,q) for i in (1,5,7,11,13,17,19,23)]
    raise ArithmeticError("missing primitive root")


def order(g,q):
    m = q-1
    for p,_ in fmpz(m).factor():
        p = int(p)
        while m%p==0 and pow(g,m//p,q)==1:
            m //= p
    return m


def direct_period(q, m):
    z,w = 3,2
    hits = 0
    for _ in range(m):
        hits += (z**8-z**4+1)%q == 0
        z,w = (17*z+24*w)%q,(12*z+17*w)%q
    require((z,w)==(3,2), "period mismatch")
    return hits


def screen(top):
    values = represented(top)
    stats = Counter()
    degrees = Counter()
    for q in primes(top):
        stats["residue"] += 1
        require(q in values, "missing form")
        stats["cm"] += int(values[q])
        zs = primitive_roots(q)
        pair = [z for z in zs if pow(z*z-1,(q-1)//2,q)==1]
        require(len(pair) == 8*int(values[q]), "CM versus squares")
        both = [z for z in pair if pow(z-1,(q-1)//2,q)==1]
        stats["both"] += int(bool(both))
        if not both and q>4096:
            continue
        gamma = (3+2*int(fmpz(2).sqrtmod(q)))%q
        m = order(gamma*gamma,q)
        inv = pow(gamma,-1,q)
        hits = 0
        for z in both:
            v = (z+int(fmpz((z*z-1)%q).sqrtmod(q)))%q
            if pow(v*inv,m,q)==1:
                hits += 2  # inversion preserves the odd coset
        if q<=4096:
            require(hits==direct_period(q,m), "wrong progression count")
            stats["direct_period_checks"] += 1
        if both:
            degrees[str(hits)] += 1
            stats["actual"] += int(bool(hits))
    return dict(bound=top,counts=dict(stats),progressions_if_both=dict(degrees))


if __name__ == "__main__":
    require(sys.argv[1:] in ([],["--record"]), "use --record or no arguments")
    data = dict(controls=controls(),sieve=screen(1<<20))
    path = Path(__file__).with_name("result.json")
    if sys.argv[1:]:
        with path.open("x") as output:
            json.dump(data,output,indent=2)
            output.write("\n")
    require(json.loads(path.read_bytes())==data, "changed controls")
    print(data)
