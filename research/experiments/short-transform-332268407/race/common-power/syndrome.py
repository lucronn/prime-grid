"""Recover zero, one or two candidate labels from 55 bits of parity data.

The data must be computed from the representations or primality labels.
Knowing only the candidate indices gives no such data.
"""
from collections import Counter
from math import exp, gcd, isqrt, log1p
import json
import sys
from random import Random

from identity import prime
from parity import lattice
from pool import A, COUNT, HERE, M, REPORT, check

POLY = (1<<27) | 0b100111  # X^27 + X^5 + X^2 + X + 1 over F_2
WIDTH = 27
MASK = (1<<WIDTH)-1


def multiply(a,b):
    c = 0
    while b:
        if b & 1:
            c ^= a
        b >>= 1
        a <<= 1
        if a > MASK:
            a ^= POLY
    return c


def power(a,n):
    out = 1
    while n:
        if n & 1:
            out = multiply(a,out)
        a = multiply(a,a)
        n >>= 1
    return out


def remainder(a,b):
    while a and a.bit_length()>=b.bit_length():
        a ^= b << (a.bit_length()-b.bit_length())
    return a


def irreducible():
    # Rabin's test. The sole prime divisor of the extension degree is 3.
    check(power(2,1<<27)==2, "X does not return under Frobenius")
    a,b = POLY, power(2,1<<9)^2
    while b:
        a,b = b,remainder(a,b)
    check(a==1, "reducible field polynomial")


def cube(x):
    return multiply(x,multiply(x,x))


def label(j,a=A):
    # Bits m+1 through m+27 of N-1 are an invertible affine image of j.
    return ((a*(6*j+1))>>1)&MASK


def index(x,a=A):
    return (x-a//2)*pow(3*a,-1,COUNT)%COUNT


def pack(x):
    return 1 | x<<1 | cube(x)<<(WIDTH+1)


def decode(word,a=A):
    """Under the two-hit promise return sorted j. Reject malformed syndromes."""
    s = (word>>1)&MASK
    third = word>>(WIDTH+1)
    if word&1:
        return [index(s,a)] if cube(s)==third else None
    if not s:
        return [] if not third else None
    # For x+y=s, xy/s² = 1+(x³+y³)/s³. Solve t²+t=xy/s² by half-trace.
    d = 1 ^ multiply(third, power(cube(s),MASK-1))
    t = d
    for _ in range((WIDTH-1)//2):
        t = multiply(t,t)
        t = multiply(t,t)^d
    if (multiply(t,t)^t) != d:
        return None
    x = multiply(s,t)
    return sorted((index(x,a),index(s^x,a)))


def weighted(x,y,m):
    return pack(((x*x+y*y-1)>>(m+1))&MASK)


def check_lattice():
    # Direct point enumeration at small m is independent of the lifting code.
    trials = Counter()
    for a,m in [(1,6),(1,8),(1,10),(1,12),(25,10)]:
        count = ((1<<m)-1-a)//(6*a)+1
        first = 1+(a<<m)
        step = 6*a<<m
        top = first+step*(count-1)
        observed = [0]*count
        for x in range(1,isqrt(top)+1,2):
            for y in range(2,isqrt(top-x*x)+1,2):
                j,r = divmod(x*x+y*y-first,step)
                if r == 0 and j>=0 and gcd(x,y)==1:
                    observed[j] ^= weighted(x,y,m)
        _, lifted = lattice(m,a,count)
        for j, word in enumerate(observed):
            truth = prime(first+j*step)
            check(word == (pack(label(j,a)) if truth else 0), "wrong lattice weight")
            check(lifted[j]%2==truth, "lifting mismatch")
        for start in range(0,count,8):
            group = range(start,min(count,start+8))
            truth = [j for j in group if prime(first+j*step)]
            total = 0
            for j in group:
                total ^= observed[j]
            result = decode(total,a)
            if len(truth)<=2:
                check(result==truth,"wrong recovered indices")
            trials[len(truth)] += 1
    return {str(t):n for t,n in sorted(trials.items())}


def controls():
    irreducible()
    check(COUNT==1<<WIDTH and A%2, "wrong assignment space")
    cases = [[],[0],[COUNT-1],[0,COUNT-1],[index(0),index(1)]]
    rng = Random(44031)
    for size in (1,2,3):
        cases.extend(rng.sample(range(COUNT),size) for _ in range(256))
    for js in cases:
        signature = 0
        for j in js:
            signature ^= pack(label(j))
        expected = sorted(js) if len(js)<=2 else None
        check(decode(signature)==expected and signature.bit_length()<=55,"bad synthetic case")
    return dict(synthetic=len(cases),lattice_groups=check_lattice())


def model():
    report = json.loads(REPORT.read_bytes())
    updated = json.loads((HERE/"aggregate-collision/result.json").read_bytes())
    survivors = updated["collisions"]["total"]
    check(updated["parent_sha256"]==report["native"]["kept_sha256"] and
          survivors+updated["composite_indices"]==report["native"]["kept"], "sieve mismatch")
    bits = M + (A*report["design"]["first_u"]).bit_length()-1
    p = exp(0.5772156649015329)*28/bits
    zero = exp(survivors*log1p(-p))
    one = zero*survivors*p/(1-p)
    two = one*(survivors-1)*p/(2*(1-p))
    return dict(survivors=survivors, p=p, empty=zero, singleton=one, doubleton=two,
                one_or_two=one+two, at_least_three=1-zero-one-two)


if __name__=="__main__":
    check(sys.argv[1:] in ([], ["--record"]), "use --record or no arguments")
    result = dict(controls=controls(), model=model())
    print(result)
    output = HERE/"syndrome.json"
    if sys.argv[1:]:
        with output.open("x") as f:
            json.dump(result,f,indent=2)
            f.write("\n")
    check(json.loads(output.read_bytes())==result, "different syndrome results")
