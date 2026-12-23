"""Exact checks for the polynomial smallness obstruction and primitive pairings."""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations
import json
from math import factorial, gcd, isqrt, prod
import sys

from parity import odd_roots
from pool import A, COUNT, HERE, M, REPORT, check, primes


def check_lifts():
    # All calculations use only short residues of the real inputs.
    inputs = json.loads(REPORT.read_bytes())["design"]
    total = 0
    for u in [inputs["first_u"], inputs["last_u"]]:
        for i in range(64):
            x = 25+960*i
            for p in [2,3,5]:
                mod = p**65
                value = (1+A*u*pow(2,M,mod)-x*x)%mod
                # Lift the square root one digit at a time, retaining both signs.
                roots = [0]
                step = 1
                for _ in range(65):
                    roots = [r+j*step for r in roots for j in range(p)
                             if ((r+j*step)**2-value)%(step*p) == 0]
                    step *= p
                check(roots and all((-r)%mod in roots for r in roots), "no opposite lift")
                check(all(gcd(r,mod) == (4 if p==2 else 1) for r in roots), "bad valuation")
                total += 1
    return total


def valuation(n,p):
    result = 0
    while n%p == 0:
        result += 1
        n //= p
    return result


def denominator_checks():
    counts = 0
    nodes = 0
    for p in primes(251):
        if p < 7:
            continue
        squares = {k*k%p for k in range(1,p)}
        for n in range(1,p):
            good = [x for x in range(p) if (n-x*x)%p in squares]
            size = len(good)
            check(4*size >= p and 2*size+(2 if n in squares else 0) ==
                  p-(1 if p%4==1 else -1), "incorrect character count")
            counts += 1
            if n > 4:
                continue
            for d in [1,2,5,8,19,31]:
                xs = [good[i%size]+p*(i//size) for i in range(d+1)]
                bound = valuation(factorial(4*d),p)
                for x in xs:
                    den = prod(abs(y-x) for y in xs if y!=x)
                    check(valuation(den,p) <= bound, "Lagrange denominator")
                    nodes += 1
    for d in range(1,161):
        f = factorial(d)
        check(prod(p**valuation(f,p) for p in [2,3,5]) <= 6**d, "factorial part")
    return dict(character_counts=counts, lagrange_nodes=nodes)


def pairing_checks():
    totals = Counter()
    for row in json.loads((HERE/"parity.json").read_bytes())["controls"]:
        m, a, count = row["m"], row["a"], row["count"]
        base = 1+(a<<m)
        step = 6*(a<<m)
        largest = base+step*(count-1)
        points = defaultdict(list)
        for y in range(4,isqrt(largest)+1,4):
            for x in odd_roots(y,m):
                n = x*x+y*y
                if base<=n<=largest and (n-base)%step == 0 and gcd(x,y)==1:
                    points[n].append((x,y))
        used = {}
        for n, reps in points.items():
            totals["points"] += len(reps)
            totals["multiple_norms"] += len(reps)>1
            for (x,y),(s,t) in combinations(reps,2):
                dx, dy = s-x, t-y
                common = gcd(dx,dy)
                length = (dx//common)**2+(dy//common)**2
                denominator = length//gcd(length,2)
                first = gcd(x*t-y*s,n)
                second = gcd(x*t+y*s,n)
                check(1<first<n and first*second==n and gcd(first,second)==1,
                      "complementary factors")
                check(first==denominator==gcd(dx*dx+dy*dy,n), "reflection denominator")
                totals["pairs"] += 1
                if all(n%q for q in range(2,count+1)):
                    check(denominator>count and used.setdefault(denominator,n)==n,
                          "unexpected reuse")
                    totals["presieved_pairs"] += 1
    return dict(totals)


def thresholds():
    data = json.loads(REPORT.read_bytes())["design"]
    check(data["m"] == M and data["a"] == A and COUNT == 2**27, "wrong family")
    lo = M+(A*data["first_u"]).bit_length()-1
    hi = M+(A*data["last_u"]).bit_length()
    # R>2^floor(lo/2); use 1/R < 2^-1000 to bound the end effects.
    tiny = Fraction(1,2**1000)
    grid = Fraction(1,1920)-tiny-(hi//27)*(Fraction(1,1920*COUNT)+tiny)
    check(grid>Fraction(1,4096) and lo//2 > 1000, "grid too small")
    check(2**4*3**2*5 < 6**4 and (2*3)**2 * 8*11520 < (2*960)**2, "coefficient bound")
    check(2*COUNT+1+2*(4*COUNT)**2 < 2**60, "covering estimate")
    # Distance of short shifts and norms of bit-window displacements.
    radial_bits = (hi+1)//2
    movement_bits = M//2+13
    check(2+radial_bits+movement_bits-M <= (6*A).bit_length()-1, "norm gap")
    check(2*((1<<13)-1)**2 < COUNT, "window too large")
    return dict(bits_N_lower=lo,bits_N_upper=hi,degree_cap=COUNT,
                grid_lower_power_of_two=lo//2-12,
                polynomials_lower_power_of_two=lo//4-12-60,
                displacement_bits=movement_bits)


if __name__=="__main__":
    check(sys.argv[1:] in ([],["--record"]), "use --record or no option")
    result = dict(lifts=check_lifts(),denominators=denominator_checks(),
                  pairings=pairing_checks(),bounds=thresholds())
    print(result)
    output = HERE/"grid.json"
    if sys.argv[1:]:
        with output.open("x") as f:
            json.dump(result,f,indent=2)
            f.write("\n")
    check(result == json.loads(output.read_bytes()), "grid checks changed")
