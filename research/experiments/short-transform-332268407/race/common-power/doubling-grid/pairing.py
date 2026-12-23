"""Compare two Miller evaluations with explicit rational halving on the torsion grid."""
from collections import Counter
import json
import sys

from flint import arb, ctx, fmpz

from descent import HERE, check, local, norm, orbit
from scan import candidate


def rotate(point, w, modulus):
    x, y = point
    return w*x % modulus, y


def double(point, twist, modulus):
    # Work on twist*y^2=x^3+1. The tangent is vertical at order two.
    x, y = point
    if y == 0:
        return None, None
    slope = 3*x*x * pow(2*twist*y, -1, modulus) % modulus
    x2 = (twist*slope*slope-2*x) % modulus
    y2 = (slope*(x-x2)-y) % modulus
    return (x2, y2), slope


def tangent(point, successor, slope, site, modulus):
    x, y = point
    u, v = site
    if successor is None:
        return (u-x) % modulus
    numerator = v-y-slope*(u-x)
    return numerator * pow(u-successor[0], -1, modulus) % modulus


def miller(base, sites, depth, twist, modulus):
    # Evaluate f_{2^depth,base} at all sites using the same tangents.
    values = [1]*len(sites)
    point = base
    for _ in range(depth):
        next_point, slope = double(point, twist, modulus)
        for i, site in enumerate(sites):
            line = tangent(point, next_point, slope, site, modulus)
            values[i] = values[i]**2 * line % modulus
        point = next_point
    check(point is None, "incorrect order in Miller chain")
    return values


def pair(left, right, depth, twist, modulus):
    a, = miller(left, [right], depth, twist, modulus)
    b, = miller(right, [left], depth, twist, modulus)
    return a * pow(b, -1, modulus) % modulus


def direct_bases(t, w, depth, modulus):
    p = t % modulus, 1
    twist = (t**3+1) % modulus
    p2, _ = double(p, twist, modulus)
    left, _ = double(p2, twist, modulus)
    right = rotate(left, w, modulus)
    bases = []
    for point in (left, right):
        a, b = miller(point, [p2,p], depth, twist, modulus)
        bases.append(a*pow(b, -1, modulus) % modulus)
    return bases


def radicands(t, w, depth, modulus):
    # Weil reciprocity and rotation give both bases in a single Miller chain.
    p = t % modulus, 1
    twist = (t**3+1) % modulus
    p2, slope = double(p, twist, modulus)
    left, _ = double(p2, twist, modulus)
    inverse = w*w % modulus
    sites = [p, rotate(p,inverse,modulus)]
    values = miller(left,sites,depth,twist,modulus)
    lines = [tangent(p,p2,slope,left,modulus),
             tangent(sites[1],rotate(p2,inverse,modulus),slope*w % modulus,left,modulus)]
    return [value*pow(twist*pow(line,1 << depth,modulus),-1,modulus) % modulus
            for value,line in zip(values,lines)]


def check_component(t, m, q):
    eta, halves = local(t,m,q)
    a, b = orbit(t,m,q)
    w = -a*pow(b,-1,q) % q
    twist = (t**3+1) % q
    p = t % q, 1
    d = 1 << m
    f = 4*d
    z = pair(p, rotate(p,w,q), m+2, twist, q)
    check(pow(z,f//2,q) == q-1, "imprimitive Weil pairing")
    u, v = (eta[0]-1)//f, eta[1]//f
    check((2*u-v-(q-1)//f) % d == 0, "incorrect trace")
    bases = radicands(t,w,m,q)
    check(bases == direct_bases(t,w,m,q), "local Miller compression")
    chars = [pow(r,(q-1)//d,q) for r in bases]
    expected = [pow(z,4*k,q) for k in (v,-u)]
    check(chars == expected, f"pairing sign mismatch {t} {m} {q} {chars} {expected}")
    for h in range(1,m+1):
        passes = all(pow(c,1 << (m-h),q) == 1 for c in chars)
        check(passes == (h <= halves), "halving disagreement")
    return halves, z, bases


def deep_control():
    # q=Norm(1+2^24*(4+2*omega)). The untwisted order is 3*2^50.
    # Triple to kill the odd part, then double twelve times to get
    # a point of order 8192 from one with maximal 2-primary order.
    q = 12*(1 << 48)+6*(1 << 24)+1
    check(fmpz(q).is_prime(), "bad control prime")
    w = (6 << 24)+1
    check((w*w+w+1) % q == 0, "bad cubic root")
    for x in range(1,100):
        if fmpz(x**3+1).jacobi(q) != 1:
            continue
        y = int(fmpz(x**3+1).sqrtmod(q))
        (u,v), _ = double((x,y),1,q)
        if u == x:
            continue
        slope = (v-y)*pow(u-x,-1,q) % q
        tx = (slope*slope-u-x) % q
        point = tx, (slope*(x-tx)-y) % q
        for _ in range(12):
            point, _ = double(point,1,q)
            if point is None:
                break
        if point is None:
            continue
        for _ in range(3):
            t = point[0]
            a,b = orbit(t,11,q)
            if (a+b*w) % q == 0 and b % q != 0:
                t += ((1-t) % 6)*q
                halves,z,_ = check_component(t,11,q)
                check(halves >= 11, "failed deep positive control")
                return dict(q=q,t=t,w=w,halvings=halves,root=z)
            point = rotate(point,w,q)
    raise ArithmeticError("missing deep control")


def small():
    passing = []
    local_passes = []
    count = 0
    components = 0
    for m, seeds in ((1, range(1,200,6)), (2, [1,19,31])):
        for t in seeds:
            pi = orbit(t,m)
            n = norm(pi)
            w = -pi[0]*pow(pi[1],-1,n) % n
            bases = radicands(t,w,m,n)
            check(bases == direct_bases(t,w,m,n), "composite Miller compression")
            d = 1 << m
            residues = [pow(r,(n-1)//d,n) for r in bases]
            factors = fmpz(n).factor()
            prime = bool(fmpz(n).is_prime())
            count += 1
            if residues == [1,1]:
                passing.append([m,t])
            check((residues == [1,1]) == prime, "changed small Euler controls")
            passed_all = True
            for prime_factor, _ in factors:
                q = int(prime_factor)
                halves, _, reduced = check_component(t,m,q)
                components += 1
                passed_all &= halves >= m
                check(reduced == [r % q for r in bases], "base reduction")
                check([r % q for r in residues] == residues_at_factor(t,m,q,reduced,n),
                      "small residue reduction")
            if passed_all and not prime:
                local_passes.append([m,t,n])
    return dict(inputs=count, components=components, primes=passing,
                composites_passing_local=local_passes)


def residues_at_factor(t, m, q, bases, full=None):
    # Reduce the exponent of the whole-number test, not the local character.
    d = 1 << m
    modulus = d*(q-1)
    remainder = candidate(t,m,modulus)
    check(remainder % d == 1, "bad test exponent")
    if full is not None:
        check(remainder == full % modulus, "wrong exponent reduction")
    exponent = (remainder-1)//d
    return [pow(r,exponent,q) for r in bases]


def target():
    grid = json.loads((HERE/"scan.json").read_bytes())["target"]
    verified = json.loads((HERE/"verify.json").read_bytes())
    check(grid["factors"] == verified["hits"], "factor list mismatch")
    m = grid["depth"]
    histogram = Counter()
    rejected = set()
    failure_count = [0,0]
    for t,q in grid["factors"]:
        halves, _, bases = check_component(t,m,q)
        histogram[halves] += 1
        residues = residues_at_factor(t,m,q,bases)
        for i,value in enumerate(residues):
            if value != 1:
                failure_count[i] += 1
                rejected.add(t)
    check(len(rejected) == grid["rejected"], "missing a known composite")
    ctx.prec = 192
    sizes = []
    for t in range(verified["start"], verified["start"]+verified["step"]*verified["count"],
                   verified["step"]):
        exponent = (candidate(arb(t),m)-1)/(1 << m)
        sizes.append(int((exponent.log()/arb(2).log()).floor().unique_fmpz()))
    return dict(components=sum(histogram.values()),
                halvings={str(k):v for k,v in sorted(histogram.items())},
                failed_by_base=failure_count, rejected=len(rejected),
                binary_squares_per_power=[min(sizes),max(sizes)])


if __name__ == "__main__":
    result = dict(small=small(), positive=deep_control(), target=target())
    path = HERE/"pairing.json"
    if sys.argv[1:] == ["--record"]:
        with path.open("x") as stream:
            json.dump(result,stream,indent=2)
            stream.write("\n")
    check(json.loads(path.read_bytes()) == result, "changed pairing checks")
    print(result)
