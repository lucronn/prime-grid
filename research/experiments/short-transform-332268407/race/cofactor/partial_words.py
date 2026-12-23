"""How much of an LL square can be inferred from rotated residue windows?

Fix M=f*C=2^p-1. We know L mod f and any w-bit cyclic window of L.
Let X = 2^-r L mod M align this window with the low bits. A proposed
v-bit window of L^2-2 at offset s similarly fixes low bits of Y, with
Y = a X^2+b mod M, a=2^(2r-s), b=-2^(1-s). The known residues mod f fix
X and Y mod f. The allowed X and Y in [0,M) form progressions of step
f*2^w and f*2^v. Modulo C their steps are units, and the lengths are
at least floor(C/2^w) and floor(C/2^v), respectively. Write A,B for
these sets in Z/C. A solution y=a x^2+b mod C lifts to the required
solution mod M because the equation already holds mod f.

For a progression of unit step d (gcd(d,C)=1), the normalized Fourier
coefficient at frequency j is bounded by 1/(2|jd|_C) if j is nonzero,
by summing the geometric progression and using sin(pi t)>=2t on
[0,1/2]. Here |u|_C is the least absolute representative. Thus the
Fourier l1 norm of 1_A is <=2+ln(C). For 1_B the weighted nonzero sum,
with weight sqrt(gcd(j,C)), is <=(1+ln C)*sum_{d|C} 1/sqrt(d) by
grouping the harmonic sum over all divisors of gcd(j,C).

Every prime divisor of C has order of 2 equal to p and is 1 mod 2p.
If there are h distinct such primes, the j-th is at least 2pj+1 and
h<p/29. The log of the divisor sum above is bounded by
sum_j 1/(sqrt(2pj+1)-1) < 4 sqrt(h/(2p)) < 4/sqrt(58) < ln 2.
For odd C the complete sum of exp(2pi i (ja x^2+kx)/C) has magnitude
<=sqrt(C*gcd(j,C)): square its magnitude, group by the difference
between x values and use orthogonality of the resulting linear sum.

Expanding 1_A(x)1_B(ax^2+b) and summing over x therefore counts
|A||B|/C +/- 2 sqrt(C)(2+ln C)^2 solutions. The main term is at least
C/2^(w+v+2) if 2^max(w,v)<=C. This proves compatibility for EVERY PAIR
of windows under the square and factor-residue constraints whenever
the main term beats the error. It does not impose the original LL seed
or equality to the full trace modulo C.
"""
import csv
from hashlib import sha256
import json
from math import gcd, isqrt
from pathlib import Path
import sys

import ll_radicals as ll
from cofactor_screen import require

root=Path(__file__).resolve().parent


def rotate(x,offset,p):
    return (x>>offset) | ((x & ((1<<offset)-1))<<(p-offset))


def progression(word,width,residue,f,m):
    step=1<<width
    first=residue+f*((word-residue)*pow(f,-1,step)%step)
    return range(first,m,f*step)


def control(p,f):
    # Use both prime and composite C. Exhaustively compare every pair of
    # windows to the CRT construction at scattered offsets including wrap.
    m=(1<<p)-1
    c=m//f
    require(f*c==m and gcd(f,c)==1,"bad control")
    l=4
    for _ in range(p-2):
        l=(l*l-2)%m
    rows=0
    for r,s in ((0,0),(p-2,1),(5,p-1),(p-1,p-2)):
        xr=l*pow(2,-r,f)%f
        yr=(l*l-2)*pow(2,-s,f)%f
        a=pow(2,2*r-s,c)
        b=-pow(2,1-s,c)
        w,v=3,2
        direct=[[0]*(1<<v) for _ in range(1<<w)]
        for x in range(l%f,m,f):
            y=(x*x-2)%m
            direct[rotate(x,r,p)%(1<<w)][rotate(y,s,p)%(1<<v)]+=1
        allowed=[{y%c for y in progression(t,v,yr,f,m)} for t in range(1<<v)]
        for u in range(1<<w):
            aligned=progression(u,w,xr,f,m)
            require(len(aligned)>=c//(1<<w),"too few lifts")
            images=[(a*x*x+b)%c for x in aligned]
            for t,points in enumerate(allowed):
                require(direct[u][t]==sum(y in points for y in images),"incorrect window count")
                rows+=1
    return dict(p=p,f=f,C=c,comparisons=rows)


def evaluate():
    base=root/"ll-factored.csv"
    records=csv.DictReader(base.read_text().splitlines()[1:])
    rows={int(r["Exponent"]):r for r in records}
    cases=ll.archive_cases()
    checks=[]
    for case in cases:
        p,f=case["p"],int(case["f"])
        row=rows[p]
        shift=int(row["Shift count"])
        require(row["Residue"]==case["published_low"] and 0<=shift<p,"archive word changed")
        require(2*p>1<<29 and p%2 and all(p%d for d in range(3,isqrt(p)+1,2)),"bad exponent")
        require(pow(2,p,f)==1 and gcd((pow(2,p,f*f)-1)//f,f)==1,"invalid factor")
        lower=p-1-f.bit_length()
        require(lower==case["log2_C_lower_bound"],"bad logarithm")
        # ln 2 < 0.7, and ln 2 > 2/3 > 4/sqrt(58).
        require(20+7*p < 10*(1<<28),"logarithm bound")
        # Error < 2^57 sqrt(C). Require w+v+2+57 < lower/2.
        max_total=(lower-1)//2-59
        require(2*(max_total+59)<lower<=2*(max_total+60),"threshold mismatch")
        checks.append(dict(p=p,shift=shift,word=row["Residue"],lower_log2_C=lower,
                           guaranteed_combined_bits=max_total))
    return dict(sha256=sha256(base.read_bytes()).hexdigest(),cases=checks,
                guaranteed_all=min(row["guaranteed_combined_bits"] for row in checks),
                controls=[control(11,23),control(11,1),control(29,233*1103),control(29,233*2089)])


if __name__=="__main__":
    require(sys.argv[1:] in ([],["--record"]),"bad argument")
    data=evaluate()
    dest=root/"partial_words.json"
    if sys.argv[1:]:
        with dest.open("x") as output:
            json.dump(data,output,indent=2)
            output.write("\n")
    require(data==json.loads(dest.read_bytes()),"result mismatch")
    print(data["guaranteed_all"],"bits for all",len(data["cases"]),"cases",data["controls"])
