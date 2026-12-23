"""Compare componentwise halving with the product of the oriented Frobenius values."""
from collections import Counter
import json
from math import gcd
import sys

from flint import fmpz
from scan import HERE, check


def mul(left, right):
    a, b = left
    c, d = right
    return a*c-b*d, a*d+b*c-b*d


def norm(value):
    a, b = value
    return a*a-a*b+b*b


def v2(n):
    check(n != 0, "valuation at zero")
    return (n & -n).bit_length()-1


def content_order(value):
    a, b = value
    return v2(gcd(a-1, b))


def generator(q, w, f):
    # Euclidean algorithm in Z[omega]. Coordinate errors <= 1/2 give
    # squared distance <= 3/4, so each division decreases the norm.
    x, y = (q,0), (-w,1)
    while y != (0,0):
        a, b = y
        u, v = mul(x, (a-b,-b))
        d = norm(y)
        quotient = ((2*u+d)//(2*d), (2*v+d)//(2*d))
        h, k = mul(y, quotient)
        x, y = y, (x[0]-h, x[1]-k)
        check(norm(y) < norm(x), "Eisenstein division")
    check(norm(x) == q and (x[0]+w*x[1]) % q == 0, "wrong orientation")
    for _ in range(6):
        if (x[0]-1) % f == x[1] % f == 0:
            return x
        x = mul(x,(1,1))
    raise ArithmeticError("no unit gives the required torsion")


def orbit(t, m, modulus=None):
    x, z = t, 1
    for _ in range(m):
        x, z = x*(x**3-8*z**3), 4*z*(x**3+z**3)
        if modulus is not None:
            x %= modulus
            z %= modulus
    return x*x+2*z*z, 2*z*(x+z)


def halve(x, w, q):
    u = (x+1) % q
    v = (x+w) % q
    z = (x+w*w) % q
    check(u*v*z % q != 0, "unexpected two-torsion")
    if pow(u*v,(q-1)//2,q) != 1 or pow(u*z,(q-1)//2,q) != 1:
        return None
    a = int(fmpz(u*v).sqrtmod(q))
    b = int(fmpz(u*z).sqrtmod(q))
    c = a*b*pow(u,-1,q) % q
    h = (x+a+b+c) % q
    check((h*(h**3-8)-4*x*(h**3+1)) % q == 0, "incorrect half")
    return h


def local(t, m, q):
    a, b = orbit(t, m, q)
    w = -a*pow(b,-1,q) % q
    check((w*w+w+1) % q == 0, "missing cubic root")
    f = 1 << (m+2)
    eta = generator(q, w, f)
    u, v = (eta[0]-1)//f, eta[1]//f
    signs = [int(fmpz((t+1)*(t+z)).jacobi(q)) for z in (w, w*w % q)]
    check(signs == [(-1)**(u % 2), (-1)**(v % 2)], "wrong halving signs")
    # Test the sign determined by rational three-torsion independently.
    twist = 1 if pow(t**3+1,(q-1)//2,q) == 1 else -1
    check((sum(eta)-twist) % 3 == 0, "wrong twist")
    expected = content_order(eta)-m-2
    x = t % q
    for _ in range(expected):
        x = halve(x,w,q)
        check(x is not None, "missing half")
    check(halve(x,w,q) is None, "extra half")
    return eta, expected


def small():
    cancellations = 0
    examples = []
    controls = 0
    for m, last in ((1,144),(2,13)):
        for t in range(1,last+1,6):
            pi = orbit(t,m)
            n = norm(pi)
            if n.bit_length() > 135:
                continue
            w = -pi[0]*pow(pi[1],-1,n) % n
            differences = (t+1, t+w, t+w*w % n)
            check(all(fmpz(d).jacobi(n) == 1 for d in differences),
                  "individual Jacobi cancellation")
            check(all(fmpz((t+1)*d).jacobi(n) == 1 for d in differences[1:]),
                  "paired Jacobi cancellation")
            aggregate = (1,0)
            factors = []
            for p, e in fmpz(n).factor():
                q = int(p)
                eta, depth = local(t,m,q)
                for _ in range(e):
                    aggregate = mul(aggregate,eta)
                factors.append(dict(q=q, exponent=e, generator=list(eta), halvings=depth))
            check(aggregate == pi, "Frobenius product")
            controls += 1
            required = content_order(pi)-m-2
            if all(row["halvings"] < required for row in factors):
                cancellations += 1
                if len(examples) < 2:
                    examples.append(dict(t=t, depth=m, n=n, pi=list(pi),
                                         required=required, factors=factors))
    return dict(inputs=controls, cancellations=cancellations, examples=examples)


def target():
    grid = json.loads((HERE/"scan.json").read_bytes())["target"]
    verified = json.loads((HERE/"verify.json").read_bytes())
    check(grid["trial_sha256"] == verified["primes_sha256"], "different prime grids")
    check(grid["factors"] == verified["hits"], "different hits")
    m = grid["depth"]
    profile = {}
    for t in range(verified["start"], verified["start"]+verified["step"]*verified["count"],
                   verified["step"]):
        k = content_order(orbit(t,1))+2*m-2
        check(k >= 2*m+2, "content lower bound")
        check(content_order(orbit(t,m,1 << (k+1))) == k, "content propagation")
        profile[t] = k-m-2
    depths = Counter()
    failed = set()
    for t, q in grid["factors"]:
        eta, depth = local(t,m,q)
        depths[depth] += 1
        if depth < profile[t]:
            failed.add(t)
    check(len(failed) == grid["rejected"], "halving test missed a known composite")
    check(max(depths) < min(profile.values()), "overlapping profiles")
    return dict(required={str(k):v for k,v in sorted(Counter(profile.values()).items())},
                local={str(k):v for k,v in sorted(depths.items())},
                inputs=len(profile), components=sum(depths.values()), rejected=len(failed))


if __name__ == "__main__":
    data = dict(small=small(), target=target())
    path = HERE/"descent.json"
    if sys.argv[1:] == ["--record"]:
        with path.open("x") as stream:
            json.dump(data, stream, indent=2)
            stream.write("\n")
    check(data == json.loads(path.read_bytes()), "changed descent controls")
    print(data["small"]["inputs"], data["small"]["cancellations"], data["target"])
    print(data["small"]["examples"][:1])
