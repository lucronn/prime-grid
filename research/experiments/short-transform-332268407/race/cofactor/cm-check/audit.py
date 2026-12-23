"""Check two ways one might try to use f*C+1=2^p to prove C prime.

For a pure 2-power elliptic certificate, every prime divisor must see
a point of order E=2^m > (C^(1/4)+1)^2. If C is prime, a corresponding
curve has trace t = C+1 mod E and |t|<=2*sqrt(C). A CM construction with
discriminant -D requires 4C-t^2=D*v^2 for some v. We test this necessary
condition by bounding the squarefree part. This screens small CM
discriminants and a single large 2-power, not general ECPP certificates.

For a trace-zero curve over the putative prime field, Frobenius squared
is [-C]. A point of order E rational over degree d therefore requires
(-C)^d=1 mod E. The multiplicative group requires C^d=1 mod E. Because
f*C=-1 mod E, these give f^d=1 or (-f)^d=1. When m>v2(f^2-1), d must
be even. Then v2(f^d-1)=v2(f^2-1)+v2(d)-1 by lifting the exponent.
"""

from collections import Counter
import csv
from functools import lru_cache
from hashlib import sha256
import json
from math import gcd, isqrt, prod
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ARCHIVE = HERE.parent
BOUND = 1 << 24
COUNT = BOUND // 8
ALL = (1 << COUNT)-1


def require(test, error):
    if not test:
        raise ValueError(error)


def prime(n):
    return n > 1 and all(n % d for d in range(2, isqrt(n)+1))


PRIMES = [q for q in range(3, 128, 2) if prime(q)]


def v2(n):
    require(n > 0, "zero valuation")
    return (n & -n).bit_length()-1


def integer_threshold(c):
    # Compare E with sqrt(c)+2*c^(1/4)+1 by squaring twice, exactly.
    # E-1-sqrt(c) > 2*c^(1/4) iff E-1>sqrt(c) and
    # ((E-1)^2+c)^2 > 4*(E+1)^2*c.
    e = 1
    while (e-1)**2 <= c or ((e-1)**2+c)**2 <= 4*(e+1)**2*c:
        e *= 2
    return e


def parameters(p, f):
    require(prime(p) and 1 < f < 1 << 256 and f % 2, "bad exponent or factor")
    cmod, rem = divmod((pow(2, p, f*f)-1) % (f*f), f)
    require(not rem and gcd(cmod, f) == 1, "invalid or repeated factor")
    m = (p-f.bit_length()+2)//2
    r = p-2*m
    require(0 < m < p and 0 <= r <= 256 and (1 << r) < f < (4 << r),
            "wrong threshold interval")
    if p > 256:
        # With E=2^m, E/2<sqrt(C)<E. Also E-sqrt(C)>E/(2f),
        # which exceeds 2*sqrt(E)+1 when E>64f^2.
        require(m >= 2*f.bit_length()+6, "need a sharper Hasse comparison")
    else:
        c = ((1 << p)-1)//f
        require(integer_threshold(c) == 1 << m, "small threshold differs")
    require(m > v2(f*f-1), "extension valuation not covered")
    root = pow(2, p-m, f)
    require(root*pow(2, m, f) % f == 1, "bad inverse")
    return m, r, root


def traces(p, f, m, r, root):
    # f*t=k*E+f-1, hence k=E^-1=2^(p-m) mod f. The Hasse
    # interval lies inside -2f<=k<2f since E>f in the archive.
    require(m >= f.bit_length(), "trace enumeration requires E>f")
    for j in (-2, -1, 0, 1):
        k = root+j*f
        a = (4*f << r)-k*k
        # H=f^2*(4C-t^2)=a*E^2-2*k*(f-1)*E-(f+1)^2.
        # For E>64*f^2 the first nonzero coefficient fixes its sign.
        if p <= 256:
            h = (a << (2*m)) - (2*k*(f-1) << m) - (f+1)**2
            positive = h > 0
        else:
            positive = a > 0 or (a == 0 and k < 0)
        if positive:
            yield k, a


def discriminant_mod(m, f, k, a, modulus):
    e = pow(2, m, modulus)
    return ((a*e-2*k*(f-1))*e-(f+1)**2) % modulus


@lru_cache(maxsize=None)
def mask(q, sign):
    # Bit i represents D=8*i+7. Pack eight periods to align byte copies.
    period = sum(1 << i for i in range(8*q) if pow(8*i+7, (q-1)//2, q) == sign)
    data = period.to_bytes(q, "little")*(COUNT//(8*q)+1)
    return int.from_bytes(data[:COUNT//8], "little")


def screen(m, f, k, a):
    # For the large cases H = -(f+1)^2 mod 2^(2*v2(f+1)+3).
    # The squarefree kernel of H is therefore 7 mod 8.
    w = 2*v2(f+1)
    require(discriminant_mod(m, f, k, a, 8 << w) == 7 << w, "wrong 2-adic class")
    possible = ALL
    for ell in PRIMES:
        h = discriminant_mod(m, f, k, a, ell)
        if h:
            # H=D*(f*v)^2. For ell|H either D or v could be divisible
            # by ell, so a zero imposes no Legendre condition.
            possible &= mask(ell, pow(h, (ell-1)//2, ell))
            if not possible:
                return possible, ell
    return possible, PRIMES[-1]


def squarefree(n):
    for j in range(2, isqrt(n)+1):
        if j*j > n:
            break
        while n % (j*j) == 0:
            n //= j*j
    return n


def controls():
    tests = []
    for p, f in [(23, 47), (37, 223), (41, 13367)]:
        c = ((1 << p)-1)//f
        require(prime(c), "small cofactor is composite")
        m, r, root = parameters(p, f)
        e = 1 << m
        wanted = {t for t in range(-isqrt(4*c), isqrt(4*c)+1) if (c+1-t) % e == 0}
        got = {}
        for k, a in traces(p, f, m, r, root):
            t, rem = divmod(k*e+f-1, f)
            require(not rem and t in wanted, "wrong control trace")
            d = squarefree(4*c-t*t)
            possible, _ = screen(m, f, k, a)
            require(d < BOUND and d % 8 == 7 and possible & (1 << (d//8)),
                    "a true CM kernel was excluded")
            got[str(t)] = d
        require({int(t) for t in got} == wanted, "incomplete trace enumeration")
        order = 1 << (m-v2(f*f-1)+1)
        for base in (c, -c):
            first = next(j for j in range(1, order+1) if pow(base,j,e) == 1)
            require(first == order, "extension degree differs")
        tests.append(dict(p=p, f=f, c=c, E=e, kernels=got, extension_degree=order))
    return tests


def certificate():
    # A positive example of the pure 2-power certificate. A unit
    # discriminant and unit denominators make this doubling sequence
    # valid after reduction by EVERY prime divisor of c.
    c = ((1 << 23)-1)//47
    a, b = 89687, 169727
    require(gcd(c, 2*b*(a*a-4*b)) == 1, "singular curve")
    x, y = 56692, 102017
    points = []
    for j in range(9):
        require((y*y-x*(x*x+a*x+b)) % c == 0, "point off curve")
        points.append([x,y])
        if j < 8:
            require(gcd(c, 2*y) == 1, "nonunit denominator")
            slope = (3*x*x+2*a*x+b)*pow(2*y, -1, c) % c
            new_x = (slope*slope-a-2*x) % c
            x,y = new_x, (slope*(x-new_x)-y) % c
    require((x,y) == (0,0) and integer_threshold(c) == 512, "bad certificate endpoint")
    # (0,0) is a finite point of order 2. Hence P has order 512 at
    # every prime divisor. Hasse excludes any divisor <=sqrt(c).
    roots = bytearray(c)
    for y in range(c):
        roots[y*y % c] += 1
    cardinality = 1+sum(roots[x*(x*x+a*x+b) % c] for x in range(c))
    t = c+1-cardinality
    require(cardinality == 347*512 and t == 818 and 4*c-t*t == 7*80**2,
            "wrong curve count or discriminant")
    return dict(c=c, curve="y^2=x^3+89687*x^2+169727*x", points=points,
                order=512, group_size=cardinality, trace=t, kernel=7)


def audit():
    source = ARCHIVE/"proof_cost.json"
    doc = json.loads(source.read_bytes())
    rows = doc["screened"]+doc["remaining"]
    require(len(rows) == len({r["p"] for r in rows}) == 50, "wrong population")
    results = []
    counts = Counter()
    for row in rows:
        p, f = row["p"], int(row["divisor"])
        with (ARCHIVE/f"M{p}.csv").open() as fp:
            actual = prod({int(r["Factor"]) for r in csv.DictReader(fp)})
        require(actual == f and row["cofactor_bits"] == p+1-f.bit_length(), "input differs")
        m, r, root = parameters(p, f)
        v = v2(f*f-1)
        checks = []
        for k, a in traces(p, f, m, r, root):
            possible, ell = screen(m, f, k, a)
            require(possible == 0, f"CM kernel survived at p={p}, k={k}")
            checks.append(dict(k=k, last_prime=ell))
        require(2 <= len(checks) <= 4, "unexpected number of traces")
        counts[str(len(checks))] += 1
        results.append(dict(p=p, f=str(f), m=m, v2_f2_minus_1=v, degree_power=m-v+1,
                            traces=checks))
    return dict(input_sha256=sha256(source.read_bytes()).hexdigest(),
                cm_exclusive_bound=BOUND, cofactor_count=len(results),
                trace_count=sum(len(r["traces"]) for r in results),
                max_prime=max(t["last_prime"] for r in results for t in r["traces"]),
                by_trace_count=dict(counts), min_m=min(r["m"] for r in results),
                max_v=max(r["v2_f2_minus_1"] for r in results),
                min_degree_power=min(r["degree_power"] for r in results),
                controls=controls(), certificate=certificate(), results=results)


if __name__ == "__main__":
    require(sys.argv[1:] in ([], ["--record"]), "usage: audit.py [--record]")
    report = audit()
    target = HERE/"audit.json"
    if sys.argv[1:]:
        with target.open("x") as output:
            json.dump(report, output, indent=2)
            output.write("\n")
    require(report == json.loads(target.read_bytes()), "replay differs")
    print({k:v for k,v in report.items() if k not in ("results", "controls", "certificate")})
    print("Control traces",sum(len(t["kernels"]) for t in report["controls"]))
    print("Certificate", report["certificate"])
