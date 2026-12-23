"""Check common-order, cyclotomic-height and simultaneous register bounds.

Run nice -n 19 python3 -B check.py to check result.json against the prior sieve.
"""
from fractions import Fraction
import gzip
from hashlib import sha256
import json
from math import ceil, comb, exp, gcd, isqrt, log, log1p, prod
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
QUARTETS = HERE.parents[1] / "quartets"


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def prime_powers(n):
    factors = []
    p = 3
    while p*p <= n:
        power = 1
        while n % p == 0:
            n //= p
            power *= p
        if power > 1:
            factors.append((p, power))
        p += 2
    if n > 1:
        factors.append((n, n))
    return factors


def jacobi(a, n):
    # Independent quadratic reciprocity computation.
    sign = 1
    a %= n
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                sign = -sign
        if a % 4 == 3 and n % 4 == 3:
            sign = -sign
        a, n = n % a, a
    return sign if n == 1 else 0


def order(a, n):
    x = a % n
    d = 1
    while x != 1:
        x = x*a % n
        d += 1
    return d


def euler_tests():
    uniform = repeated = failures = split = mixed = 0
    for n in range(9, 600, 2):
        factors = prime_powers(n)
        if len(factors)==1 and factors[0][0]==n:
            continue
        for a in range(2, min(n, 80)):
            if gcd(a,n) != 1:
                continue
            orders = {order(a,m) for pair in factors for m in set(pair)}
            good = pow(a,(n-1)//2,n) == jacobi(a,n) % n
            if len(orders)==1:
                uniform += 1
                repeated += any(q != qe for q,qe in factors)
                d = orders.pop()
                check((n-1)%d == 0 and good, "uniform order failed")
            else:
                mixed += 1
                if not good:
                    failures += 1
                # An order dropping at one local reduction gives a gcd split.
                if any(1 < gcd(n,pow(a,d,n)-1) < n for d in orders):
                    split += 1
    check(repeated and failures and mixed == split, "missing nonuniform examples")
    check(order(4,15)==2 and pow(4,7,15)!=jacobi(4,15)%15, "bad mixed order control")
    check(order(4,3)==1 and order(4,9)==3 and pow(4,4,9)!=1, "bad prime power control")
    return dict(uniform=uniform, uniform_with_repeated_factors=repeated,
                mixed=mixed, split_by_local_order=split, mixed_failures=failures)


def mul(a,b):
    """Multiply coefficients modulo z^D+1."""
    d = len(a)
    out = [0]*d
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            if i+j < d:
                out[i+j] += x*y
            else:
                out[i+j-d] -= x*y
    return out


def conjugate(a,p):
    d = len(a)
    out = [0]*d
    for i,x in enumerate(a):
        exponent = i*p % (2*d)
        out[exponent%d] += x if exponent < d else -x
    return out


def recursive_norm(a):
    if len(a)==1:
        return a[0]
    # P(z)P(-z) = E(z^2)^2 - z^2 O(z^2)^2.
    e = mul(a[::2],a[::2])
    o = mul(a[1::2],a[1::2])
    shifted = [-o[-1]]+o[:-1]
    return recursive_norm([x-y for x,y in zip(e,shifted)])


def matrix_norm(a):
    # Independent determinant of multiplication in the power basis.
    d = len(a)
    mat = [[a[i-j] if i>=j else -a[i-j] for j in range(d)] for i in range(d)]
    sign = previous = 1
    for col in range(d-1):
        pivot = next((i for i in range(col,d) if mat[i][col]),None)
        if pivot is None:
            return 0
        if pivot!=col:
            mat[col],mat[pivot] = mat[pivot],mat[col]
            sign = -sign
        for i in range(col+1,d):
            for j in range(col+1,d):
                num = mat[i][j]*mat[col][col]-mat[i][col]*mat[col][j]
                mat[i][j],rem = divmod(num,previous)
                check(not rem,"inexact determinant")
        previous = mat[col][col]
    return sign*mat[-1][-1]


def norm_tests():
    frobenius = products = 0
    for d in (2,4,8,16):
        bases = (8,16,24,32)
        moduli = [b**d+1 for b in bases]
        check(all(gcd(abs(a-b),n)==1 for a,n in zip(bases,moduli)
                  for b in bases if a!=b),"noncoprime ideals")
        joint = [1]+[0]*(d-1)
        for b in bases:
            joint = mul(joint,[-b,1]+[0]*(d-2))
        check(recursive_norm(joint)==prod(moduli),"joint norm mismatch")
        for seed in range(1,11):
            a = [(seed+3*i+i*i)%11-5 for i in range(d)]
            seventh = a
            for _ in range(6):
                seventh = mul(seventh,a)
            difference = [x-y for x,y in zip(seventh,conjugate(a,7))]
            value = recursive_norm(difference)
            check(all(x%7==0 for x in difference) and value%7**d==0,
                  "Frobenius congruence")
            check(value==matrix_norm(difference),"Frobenius norm")
            frobenius += bool(value)
            multiple = mul(joint,a)
            value = matrix_norm(multiple)
            check(value==prod(moduli)*recursive_norm(a),"simultaneous norm")
            check(all(sum(x*b**i for i,x in enumerate(multiple))%n==0
                      for b,n in zip(bases,moduli)),"bad specialization")
            products += 1
    return dict(nonzero_frobenius_norms=frobenius, simultaneous_norms=products)


def log_bounds(denominator):
    # ln((d+1)/(d-1)) via atanh with a geometric upper bound on the tail.
    x = Fraction(1,denominator)
    terms = 16
    lower = 2*sum(x**j/j for j in range(1,2*terms,2))
    return lower, lower + 2*x**(2*terms+1)/((2*terms+1)*(1-x*x))


def steps():
    lower = 3 + log_bounds(9)[0]/log_bounds(3)[1]
    check(99_999_999*lower > 332_192_806+Fraction(4,25),"digit bound")
    check(7**5>2**14,"height bound")
    check(2**4 * Fraction(9,10)**25 > (1+Fraction(1,1<<64))**25,
          "depth rounding")
    return dict(minimum_euler_depth=332_192_740, minimum_divided_depth=332_192_718,
                input_height_bits=1<<64)


def prefix_tests():
    checks = 0
    for d in (64,128,256):
        r = 64*d
        # Compare repeated squaring with a direct alternating binomial sum.
        powers = [1,1]+[0]*(d-2)
        for _ in range(r.bit_length()-1):
            powers = mul(powers,powers)
        coefficients = [0]*d
        term = 1
        for k in range(r+1):
            coefficients[k%d] += term if k//d%2==0 else -term
            term = term*(r-k)//(k+1)
        check(powers==coefficients,"wrong negacyclic power")
        for i,x in enumerate(powers):
            if i==d//2:
                check(x==0,"wrong zero coefficient")
            else:
                check(abs(x).bit_length()>r-d//2-(r.bit_length()+6),
                      "small binomial coefficient")
                checks += 1
    return checks


def traffic(d, count, integer_width):
    # For each interval, check the height contradiction at its largest
    # batch and the coefficient-width lower bound at its smallest batch.
    states = 40*d-22
    blocks = states//31
    for start, stop, squares, width in ((1,1,8,18),(2,44,13,28),(45,count,30,39)):
        small = (79*stop-45)//2
        check(9*(1<<squares) > 40*(small+22),"insufficient height growth")
        check(79*start-45 >= 2*(width*start-1),"width estimate")
        check(width*(states//(squares+1)) >= 39*blocks,"block count")
    annual_bytes = 320*10**9 * 365*86400
    per_candidate = 39*blocks*d//8
    joint = blocks*integer_width*d//8
    chance = exp(0.5772156649015329)*44/332_192_806
    half = ceil(log(0.5)/log1p(-chance))
    return dict(states=states, blocks=blocks, annual_bytes=annual_bytes,
                joint_bytes=joint, joint_years=joint/annual_bytes,
                minimum_bytes_per_rejection=per_candidate,
                maximum_rejections_per_year=annual_bytes//per_candidate,
                heuristic_half=half, years_for_half_rejections=half*per_candidate/annual_bytes)


def quartet_bounds():
    report = json.loads((QUARTETS/"through44-summary.json").read_bytes())["result"]
    axes = []
    for p in range(5,1024,2):
        if any(p%t==0 for t in range(2,isqrt(p)+1)):
            continue
        value = p<<10
        while value<912987:
            value *= 2
        axes.append(value)
    axes = sorted(axes)[:120]
    check(axes==report["axes"] and report["L"]==1<<22,"axes changed")
    check(prod(axes[:4])>1<<79 and prod(axes[-4:])<1<<83,"base interval")
    check(all(x%(1<<10)==0 for x in axes),"base valuation")
    raw = gzip.decompress((QUARTETS/"through44-factors.u32le.gz").read_bytes())
    check(sha256(raw).hexdigest()==report["factor_sha256"],"trial factor ledger")
    check(len(raw)==4*comb(120,4) and report["exclusive_bound"]==1<<44,"coverage")
    count = sum(x==0 for x in memoryview(raw).cast("I"))
    check(count==report["unclassified"]==5262410,"survivors")
    d = 1<<22
    r = 64*d
    threshold = 79*count
    check(r+23 < threshold, "coefficient replacement bound")
    check(2*63**32 < 65**32 and 65*128 < 2**(d//64),"tail")
    check(Fraction(2,65)-Fraction(1,128)>Fraction(1,64),"nearest term gap")
    integer_width = (threshold-45)//2 + 1
    quotient_width = (threshold-68)//3 + 1
    check(2*(integer_width-1)+45 <= threshold < 2*integer_width+45,
          "integer storage threshold")
    check(3*(quotient_width-1)+68 <= threshold < 3*quotient_width+68,
          "quotient storage threshold")
    coefficient_width = r-d//2-35
    return dict(survivors=count, ledger_sha256=report["factor_sha256"],
                degree=d, threshold=threshold, integer_width=integer_width,
                integer_bytes=integer_width*d//8, quotient_width=quotient_width,
                quotient_bytes_per_vector=quotient_width*d//8, prefix_power=r,
                prefix_bits=(d-1)*coefficient_width,
                traffic=traffic(d,count,integer_width))


if __name__=="__main__":
    check(sys.argv[1:] in ([],["--record"]), "use --record or no argument")
    report = dict(euler=euler_tests(),norms=norm_tests(),depth=steps(),
                  checked_nonzero_coefficients=prefix_tests(),family=quartet_bounds())
    path = HERE/"result.json"
    if sys.argv[1:]:
        with path.open("x") as output:
            json.dump(report,output,indent=2)
            output.write("\n")
    check(report==json.loads(path.read_bytes()),"verification changed")
    print(report)
