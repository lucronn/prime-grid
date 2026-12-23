"""Local quartic and higher character controls. Use --record only once."""
from collections import Counter
import hashlib
import json
from math import prod
from pathlib import Path
import struct
import sys

from flint import fmpz


HERE = Path(__file__).resolve().parent
GRID = HERE.parent / "doubling-grid"


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def orbit(t, depth, modulus=None):
    u,v = t,1
    for _ in range(depth):
        u,v = u*(u**3-8*v**3),4*v*(u**3+v**3)
        if modulus is not None:
            u %= modulus
            v %= modulus
    return u,v


def double(point, q):
    x,y = point
    if y == 0:
        return None
    slope = 3*x*x*pow(2*y,-1,q)%q
    nx = (slope*slope-2*x)%q
    return nx,(slope*(x-nx)-y)%q


def miller(point, test, s, q):
    """Evaluate f_{2^s,point}(test) by the tangent/vertical recurrence."""
    tx,ty = test
    value = 1
    for _ in range(s):
        require(point is not None, "small torsion order")
        x,y = point
        value = value*value%q
        successor = double(point,q)
        if y==0:
            value = value*(tx-x)%q
        else:
            slope = 3*x*x*pow(2*y,-1,q)%q
            line = ty-y-slope*(tx-x)
            value = value*line*pow(tx-successor[0],-1,q)%q
        point = successor
    require(point is None and value!=0, "invalid Miller divisor")
    return value


def roots(t, m, q, w, x4):
    # The twist y^2=x^3+D^3 contains (Dt,D^2). The isomorphism to
    # y^2=x^3+1 over the algebraic closure preserves the pairing.
    D = (t**3+1)%q
    require(D!=0, "two-torsion seed")
    point = (D*t%q,D*D%q)
    result = {}
    for s in reversed(range(2,m+3)):
        x,y = point
        image = w*x%q,y
        xi = miller(image,point,s,q)*pow(miller(point,image,s,q),-1,q)%q
        require(pow(xi,1<<(s-1),q)==q-1, "pairing order")
        if s<m+2:
            require(result[s+1]**2%q==xi, "incompatible pairings")
        result[s] = xi
        if s==2:
            require(x==x4*D%q and double(point,q)==(-w*D%q,0), "wrong endpoint")
        point = double(point,q)
    return result


def local(t, m, q, full_order=False):
    require(t%6==1 and m>=1 and fmpz(q).is_prime(), "bad local input")
    require((q-1)%(1<<(m+2))==0, "wrong modulus class")
    u,v = orbit(t,m,q)
    A,B = (u*u+2*v*v)%q,2*v*(u+v)%q
    w = -A*pow(B,-1,q)%q
    require((w*w+w+1)%q==0, "not a grid divisor")
    x4 = u*pow(v,-1,q)%q
    r = (1+x4*pow(w,-1,q))%q
    i = (1+2*w)*pow(r,-1,q)%q
    require(r*r%q==3 and i*i%q==q-1 and (u+(1-r)*w*v)%q==0, "quartic factor")

    xi = roots(t,m,q,w,x4)
    require(xi[2]==i, "quarter-turn orientation")
    level = m+2 if full_order else m+1
    d = 1 << level
    powers = {pow(xi[level],j,q): j for j in range(d)}
    require(len(powers)==d, "wrong root order")
    exponents = []
    for a in (t+1,t+w,t+w*w):
        exponent = powers[pow(a,(q-1)//d,q)]
        for s,root in xi.items():
            if s<=level:
                require(pow(root,exponent,q)==pow(a,(q-1)//(1<<s),q), "symbol mismatch")
        require(pow(i,exponent,q)==pow(a,(q-1)//4,q), "quartic symbol")
        require(int(fmpz(a).jacobi(q))==(-1)**exponent, "Jacobi symbol")
        exponents.append(exponent)
    return [t,q,w,i,xi[level],*exponents]


def full_check(t,m):
    u,v = orbit(t,m)
    A,B = u*u+2*v*v,2*v*(u+v)
    n = A*A-A*B+B*B
    # Two tiny depth-two samples use known factors, checked below.
    if m==2:
        table = {1:[3169,252527585116897],
                 7:[10406889744555808548652177,17489845455781195597433576591857]}
        factors = [(q,1) for q in table[t]]
    else:
        factors = [(int(q),int(e)) for q,e in fmpz(n).factor()]
    require(prod(q**e for q,e in factors)==n, "incomplete factorization")
    rows = []
    for q,e in factors:
        row = local(t,m,q,full_order=True)
        rows.append(dict(q=q, multiplicity=e, exponents=row[-3:]))
    for j in range(3):
        total = sum(item["multiplicity"]*item["exponents"][j] for item in rows)
        require(total%(1<<(m+1))==0, "nontrivial total symbol")
        if m==1:
            require(total%8 == (4 if j==(t%4)//2 else 0), "depth-one boundary check")
    for item in rows:
        item["exponents"] = [e%(1<<(m+1)) for e in item["exponents"]]
    return rows


def small():
    inputs = 0
    components = 0
    primes = []
    cancellations = []
    example = None
    for t in range(1,200,6):
        factors = full_check(t,1)
        inputs += 1
        components += len(factors)
        if len(factors)==1 and factors[0]["multiplicity"]==1:
            primes.append(t)
        if any(any(item["exponents"]) for item in factors):
            cancellations.append(t)
        if t==7:
            example = factors
    return dict(inputs=inputs,components=components,prime_seeds=primes,
                nontrivial_local=len(cancellations),seed_7=example,
                octic=[dict(seed=t,factors=full_check(t,2)) for t in (1,7)])


def target():
    grid = json.loads((GRID/"scan.json").read_bytes())["target"]
    verified = json.loads((GRID/"verify.json").read_bytes())
    require(grid["depth"]==verified["m"]==11, "wrong depth")
    require(grid["factors"]==verified["hits"], "grid disagreement")
    hits = verified["hits"]
    digest = hashlib.sha256(b"".join(struct.pack("<QQ",*hit) for hit in hits))
    require(digest.hexdigest()==verified["hits_sha256"]==grid["factor_sha256"],
            "wrong local factor digest")
    m = grid["depth"]
    records = [local(t,m,q) for t,q in hits]
    digest = hashlib.sha256(b"".join(struct.pack("<8Q",*row) for row in records))
    counts = Counter()
    for row in records:
        a,b,c = row[-3:]
        counts["nontrivial_jacobi"] += int(any(v%2 for v in (a,b,c)))
        counts["nontrivial_paired_jacobi"] += int((a+b)%2!=0 or (a+c)%2!=0)
        counts["nontrivial_quartic"] += int(any(v%4 for v in (a,b,c)))
        counts["nontrivial_4096"] += int(any((a,b,c)))
    return dict(depth=m,components=len(records),seeds=len({row[0] for row in records}),
                counts=dict(counts),sha256=digest.hexdigest(),first=records[0])


if __name__=="__main__":
    require(sys.argv[1:] in ([],["--record"]), "use --record or no arguments")
    report = dict(small=small(),target=target())
    path = HERE/"result.json"
    if sys.argv[1:]:
        with path.open("x") as output:
            json.dump(report,output,indent=2)
            output.write("\n")
    require(json.loads(path.read_bytes())==report, "changed record")
    print(report)
