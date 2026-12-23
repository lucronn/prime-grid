"""Check all logarithm counts by scalar trace polynomials and every hit by paths."""
from itertools import product
import json
from math import gcd, log, prod
from pathlib import Path
import sys

from flint import arb, ctx, fmpz, fmpz_mat
from sieve import BOUND, START, COUNT, check, forbidden, primes, scan, sieve

PATHS = Path(__file__).resolve().parents[1]/"palindrome"
sys.path.insert(0,str(PATHS))
from verify import advance, index, START as V0


def trace(a, n, q):
    # The input is twice the real coordinate of a norm-one element.
    x,y = 2,a
    for bit in bin(n)[2:]:
        mid = (x*y-a)%q
        if bit == "1":
            x,y = mid, (y*y-2)%q
        else:
            x,y = (x*x-2)%q, mid
    return x


def count_roots(q, order):
    # z=a+b sqrt(-7), 7b = c+5a. Count the solutions of the
    # norm equation whose scalar coordinates occur in the cyclic subgroup.
    base = (-3*pow(2,-1,q))%q
    check(trace(base,order,q) == 2,"wrong period")
    for p,e in fmpz(order).factor():
        check(trace(base,order//int(p),q) != 2,"nonminimal period")
    root = int(fmpz(2).sqrtmod(q))
    count = 0
    for t in (root,-root):
        c = (14*t-12)%q
        disc = (100*c*c-128*(c*c-7))%q
        check(disc != 0 and pow(disc,(q-1)//2,q)==1,"discriminant")
        y = int(fmpz(disc).sqrtmod(q))
        for delta in (y,-y):
            twice_a = (delta-10*c)*pow(32,-1,q)%q
            count += trace(twice_a,order,q)==2
    return count


def path_value(n,modulus):
    # Use the full two-letter path matrix, independently of the scalar recurrence.
    a = fmpz_mat([[1,0,0,2],[1,0,0,-2],[0,1,0,0],[0,0,1,0]])
    def reduce_matrix(matrix):
        return fmpz_mat(4,4,[x%modulus for x in matrix.entries()])
    value = fmpz_mat([[int(i==j) for j in range(4)] for i in range(4)])
    two = a*a
    for bit in bin(n)[2:]:
        value = reduce_matrix(value*value)
        if bit=="1":
            value = reduce_matrix(value*two)
    x = sum(value[0,i] for i in range(4))
    return (pow(fmpz(2),2*n+3,modulus)-x*x)%modulus


def small_words():
    tested = 0
    for r in range(8):
        for word in product((-1,1),repeat=r):
            v = V0
            for sign in word:
                v = advance(v,sign)
            a,b,c,d = v
            u,w = a+c,b-c+2*d
            slope = 3*u*u+4*u*w-w*w
            total = 5*u*u+2*u*w+3*w*w
            delta = u*u-2*u*w-w*w
            B = 1 << (r+3)
            for j in range(13):
                x = index(v)
                v = advance(v,1)
                f = 14*x-(slope << j)
                g = 14*index(v)-(slope << (j+1))
                check((2*g+3*f)%7==0,"nonintegral companion")
                z = -(2*g+3*f)//7
                check(2*(f*f+7*z*z) == (7*B-total)**2 << (2*j),"spectral norm")
                h = r+j
                n = (8 << (2*h))-x*x
                rhs = (delta*delta-2*B*total)*(1 << (2*j)) + (8*slope*x << j)
                check(2*z*z == rhs+56*n,"additional root")
                tested += 1
    return tested


def direct_sample(active):
    # Above h=10 each N exceeds the trial bound, so a trial divisor is proper.
    start, count = 11, 1490
    mask = sieve(active,start,count)
    prime_product = fmpz.primorial_ui(BOUND)
    previous, x = 1,5
    confirmed = []
    for h in range(1,start+count):
        if h>=start:
            n = fmpz(8 << (2*h))-x*x
            check(mask[h-start] == (n.gcd(prime_product)==1),"early height")
            if h <= 120 and n.is_prime():
                confirmed.append(h)
        previous,x = x,(12 << h)-3*x-4*previous
    return dict(checked=count, remaining=sum(mask), prime_heights_through_120=confirmed)


def model(active):
    # Block endpoints bound the modeled cumulative sum of 1/log(N).
    # A Poisson mean log(2) is the median discovery threshold.
    alpha = prod(1-1/q for q in primes(BOUND))
    optimistic, conservative = 0.,0.
    early, late = None,None
    total = 0
    width = 1 << 16
    for first in range(START,START+COUNT,1<<22):
        mask = sieve(active,first,1<<22)
        for i in range(0,len(mask),width):
            h = first+i
            size = mask.count(1,i,i+width)
            optimistic += size/(alpha*2*h*log(2))
            conservative += size/(alpha*(2*(h+width-1)+3)*log(2))
            if optimistic >= log(2) and early is None:
                early = total+1
            total += size
            if conservative >= log(2):
                late = total
                return dict(min_tests=early,max_tests=late,
                            seconds_per_test_at_min=round(365.25*86400/early,4))
    raise ArithmeticError("modeled threshold not reached")


def verify():
    ctx.prec=128
    check(2*START*arb(2).log() > 99999999*arb(10).log(),"digit bound")
    check(path_value(START,6337)==0,"first height is composite")
    check(2*(START+1)*arb(2).log() > 100000000*arb(10).log(),"survivor bound")
    data,active = scan()
    check(json.loads(Path("sieve.json").read_text()) == data,"scan")
    ledger = {q:(m,roots) for q,m,roots in active}
    verified = 0
    count = 0
    for q in range(7,BOUND+1,2):
        if q%48 not in (1,7) or not fmpz(q).is_prime():
            continue
        if q in ledger:
            order, roots = ledger[q]
        else:
            order, roots = forbidden(q)
            check(not roots,"missing rows")
        if q != 7:
            check(count_roots(q,order)==len(roots),"missing logarithms")
        else:
            hits = [n for n in range(21) if path_value(n,7)==0]
            check(hits == [n for n in range(21) if n%7 in roots],"seven")
        for h in roots:
            check(path_value(h,q)==0,"direct palindrome test")
        verified += len(roots)
        count += 1
    # A separate exact product includes all primes, even the excluded classes.
    modulus = fmpz.primorial_ui(1 << 16)
    for h in data["first"]:
        check(gcd(int(path_value(h,modulus)),int(modulus))==1,"small primorial")
    return dict(verified_classes=verified, eligible_primes=count,
                prefix_suffix_checks=small_words(), trial_product=65536,
                first_values=len(data["first"]), sample=direct_sample(active),
                heuristic=model(active))


if __name__ == "__main__":
    result = verify()
    path = Path(__file__).with_suffix(".json")
    if sys.argv[1:] == ["--record"]:
        pending = path.with_suffix(".json.tmp")
        pending.write_text(json.dumps(result,indent=2)+"\n")
        pending.replace(path)
    check(json.loads(path.read_text()) == result,"verification changed")
    print(result)
