"""Bound dense sums over multiplicative cosets for the missing LL radicals."""
from math import isqrt
from pathlib import Path
from random import Random
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from ll_radicals import archive_cases, require


def divisors(n):
    small = [i for i in range(1, isqrt(n)+1) if n%i == 0]
    return sorted(set(small) | {n//i for i in small})


def bound(row, bits, extension):
    p, D = row["p"], row["D"]
    # Each embedding of the degree-d field occurs (p-1)/d times.
    # Parseval bounds the mean squared magnitude by p*2^(2*bits).
    # With sqrt(2), sum the two conjugates first, giving a factor 3.
    multiplier = 3 if extension else 1
    per_embedding = 2*bits + (p*multiplier*(1+abs(D))-1).bit_length()
    cost = (2 if extension else 1)*per_embedding
    lower = p-1-int(row["f"]).bit_length()
    require(lower == row["log2_C_lower_bound"], "cofactor size mismatch")
    return lower//cost


def multiply(x, y):
    # Convolution modulo z^p-1. Evaluation at z=2 modulo M and
    # reduction modulo the p-th cyclotomic polynomial both factor through it.
    p = len(x)
    out = [0]*p
    for i, a in enumerate(x):
        for j, b in enumerate(y):
            out[(i+j)%p] += a*b
    return out


def difference(a, b, scale=1):
    return [x-scale*y for x,y in zip(a,b)]


def evaluate(x):
    return sum(a<<i for i,a in enumerate(x))


def small_controls():
    rng = Random(1801)
    tests = 0
    for p in (5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43):
        m = (1<<p)-1
        t = 1<<((p+1)//2)
        require((t*t-2)%m == 0, "sqrt(2) specialization failed")
        g = next(a for a in range(2,p) if len({pow(a,i,p) for i in range(p-1)}) == p-1)
        G = sum((1 if pow(i,(p-1)//2,p)==1 else -1)<<i for i in range(1,p))
        require((G*G - (p if p%4==1 else -p))%m==0, "Gauss identity failed")
        for d in divisors(p-1):
            def period_form():
                coeff = [rng.randint(-7,7) for _ in range(d)]
                if not any(coeff):
                    coeff[0] = 1
                poly = [0]*p
                for i in range(p-1):
                    poly[pow(g,i,p)] = coeff[i%d]
                return poly
            for D in (-1, -3, 3):
                a, b, c, e = [period_form() for _ in range(4)]
                A = difference(multiply(a,a), multiply(c,c), D)
                B = difference(multiply(b,b), multiply(e,e), D)
                cross = difference(multiply(a,b), multiply(c,e), D)
                real = difference(A, B, -2)
                full = difference(multiply(real,real), multiply(cross,cross), 8)
                for ext, poly in ((False,A), (True,full)):
                    value = evaluate(poly)%m
                    if ext:
                        direct = 1
                        for sign in (-1,1):
                            x = evaluate(a)+sign*t*evaluate(b)
                            y = evaluate(c)+sign*t*evaluate(e)
                            direct *= x*x-D*y*y
                        require(direct%m == value, "extension reduction failed")
                    else:
                        require((evaluate(a)**2-D*evaluate(c)**2)%m == value,
                                "period reduction failed")
                    # Multiply conjugates in Z[z]/(z^p-1). An invariant
                    # vector has one constant and p-1 equal other entries.
                    norm = [1]+[0]*(p-1)
                    specialized = 1
                    for i in range(d):
                        v = pow(g,i,p)
                        part = [poly[j*v%p] for j in range(p)]
                        norm = multiply(norm,part)
                        specialized = specialized*evaluate(part)%m
                    require(len(set(norm[1:]))==1, "norm is not rational")
                    integer = norm[0]-norm[1]
                    upper = (p*(1+abs(D))*49*(3 if ext else 1))**(d*(2 if ext else 1))
                    require(0<abs(integer)<=upper and integer%m==specialized,
                            "norm or Parseval bound failed")
                    tests += 1
    return tests


def analyze():
    rows = archive_cases()
    require(rows==json.loads((HERE.parent/"ll_radicals.json").read_bytes())["remaining_ll"],
            "records changed")
    values = []
    for r in rows:
        p = r["p"]
        require(p>3 and all(p%i for i in range(2,isqrt(p)+1)), "nonprime conductor")
        ds = divisors(p-1)
        entry = dict(p=p, D=r["D"])
        for name, bits, ext in (("signed",1,False), ("word",64,False), ("sqrt2",64,True)):
            cap = bound(r, bits, ext)
            first = min(x for x in ds if x>cap)
            entry[name] = dict(through=cap, first_index_outside_bound=first)
        values.append(entry)
    summary = {name:min(r[name]["through"] for r in values)
               for name in ("signed", "word", "sqrt2")}
    return dict(controls=small_controls(), uniform=summary, archive=values)


if __name__=="__main__":
    report = analyze()
    path = HERE/"bounds.json"
    if sys.argv[1:]==["--record"]:
        with path.open("x") as f:
            json.dump(report, f, indent=2)
    require(json.loads(path.read_bytes())==report, "changed bound")
    print(report["controls"],report["uniform"],len(report["archive"]))
