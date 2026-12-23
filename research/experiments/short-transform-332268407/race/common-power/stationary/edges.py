"""Check the extreme high-weight blocks against exact ballot recurrences."""
from collections import Counter
from functools import cache
from math import comb
from pathlib import Path
import sys

from test import norm_parity, require
from merged import matrix_rows
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pool import primes


def low_bit(h):
    # [s^(2h+1)] F(Q(s)), Q inverse to q/(1+q)^2.
    n = 2*h+1
    return sum(norm_parity(n-2*v) for v in range(h+1) if v&n==v)%2


@cache
def odd_ballot(p, a):
    return (p*comb(p+2*a,a)//(p+2*a))%2


@cache
def path(n, r):
    # At this edge n-r is tiny: the last choice is at least 2r-n.
    if r==0:
        return int(n==0)
    if n<r:
        return 0
    lowest = max(0,2*r-n)
    bound = ((2*r+1) ^ (1<<r.bit_length()))
    if lowest>bound:
        return 0
    result = 0
    for a in range(lowest+(n-lowest)%2,bound+1,2):
        if odd_ballot(1+2*(r-a),a):
            result ^= path((n-a)//2,r-a)
    return result


def small():
    # Use the complete merged row recurrence for a modest range of r.
    # Restrict hamming-block cases by the actual leading weight.
    rows = matrix_rows(9)
    tests = Counter()
    for m in range(5,10):
        for u in range(1,1<<(11-m),2):
            total = 0
            for r,row in enumerate(rows):
                if (r^(r>>1))>>(m-2)!=u:
                    continue
                for a in range(1,6):
                    n = (u<<(m-1))-(1<<(2*a-1))+r
                    if n<0 or n%2:
                        continue
                    n //= 2
                    require(n<1024,"need more merged coefficients")
                    value = row>>n&1
                    require(value==path(n,r),"path parity mismatch")
                    total ^= value
                    tests["row_terms"] += 1
            require(total==low_bit(u.bit_count()),"block parity mismatch")
            tests["blocks"] += 1
            tests["ones"] += total
    return tests


def full():
    m = 332192808
    u = 134218303
    trials = list(primes(65536))
    require(all((u*pow(2,m,p)+1)%p for p in trials),"rough witness removed")
    require(u.bit_count()==8 and u.bit_length()==28 and low_bit(8)==1,"wrong top block")
    require((pow(2,m,257**2)+1)%(257**2)==24929 and
            (pow(2,m,7)+1)*pow(257,-1,7)%7==6,"first composite witness")
    count = 2796198
    for choices in ((0,3,1,1,1),(1,1,0,3,1),(1,2)):
        c, h = 2, 0
        for j in choices:
            require(c>=j and odd_ballot(1+2*h,j),"invalid choice")
            h += j
            c = 2*(c-j)
        require((c,h)==((0,3) if len(choices)==2 else (2,6)),"wrong endpoint")
    r = 6*count+3+(8388602).bit_count()
    require(r==16777212 and 2*8388602==r-8 and 5*count+2<m-2-23,"wrong path count")
    return dict(rough_u=u, trial_checks=len(trials), high_total_at_least_power=m+25,
                nonzero_weights=[h for h in range(1,29) if low_bit(h)],
                prefix_paths_at_least_power=count)


if __name__=="__main__":
    print(small(),full())
