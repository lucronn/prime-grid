"""Cross-check the contraction from the unmerged transition, without a Galois assumption."""
from functools import cache
from math import comb, isqrt
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/"tower-rank"))
from merged import multiply
from check import next_layer, LANE


def require(value, message):
    if not value:
        raise ArithmeticError(message)


@cache
def paths(weight, total):
    if not total:
        return int(weight==0)
    if weight<total or weight.bit_count()>total:
        return 0
    if weight%(1<<total)==0:
        # At most total-1 successive splits of the lowest bit are possible.
        weight = (weight//(weight&-weight)) << (total-1)
    parity = 0
    for a in range(weight%2, total+1, 2):
        p = 1+2*(total-a)
        ballot = p*comb(p+2*a,a)//(p+2*a)
        if ballot%2:
            parity ^= paths((weight-a)//2,total-a)
    return parity


def low_weights(k):
    D = 1<<k
    use = (1<<D)-1
    value = 1
    for i in range(1,k+1):
        value = next_layer(value,i)
    y = sum(((value>>(r*LANE))&1)<<r for r in range(D))
    square = multiply(y,y,use)
    power = y
    out = []
    for r in range(D):
        shift = 2
        parity = 0
        while shift<=r:
            parity ^= (power>>(r-shift))&1
            shift *= 4
        out.append(parity)
        power = multiply(power,square,use)
    return out


def norm_parity(a):
    hits = 0
    for x in range(1,isqrt(a)+1,2):
        y = isqrt(a-x*x)
        hits += y>0 and y%2==0 and x*x+y*y==a
    return hits%2


def original_coordinates(predicted, count):
    mask = (1<<(2*count))-1
    delta = sum(1<<(x*x) for x in range(1,isqrt(2*count)+1,2))
    power = 1
    raw = 0
    for i in range(2*count):
        if (predicted>>i)&1:
            raw ^= power
        power = multiply(power,delta,mask)
    return sum(((raw>>(2*j+1))&1)<<j for j in range(count))


def direct_prefix(k, count):
    # Expand the original integer ballot transitions down to layer zero.
    D = 1<<k
    m = 8*D+32
    predicted = 0
    for u in range(1,2*count,2):
        parity = 0
        for a in range(1,m//4+8):
            target = (u<<(m-1))-(1<<(2*a-1))
            for r in range(0,D,2):
                parity ^= paths((target+r)//2,r)
        predicted |= parity<<u
    paths.cache_clear()
    return original_coordinates(predicted,count)


def direct(k, count):
    # Contract precisely the terms with n=2^(m-k-2) u and r<2^k.
    D = 1<<k
    weights = low_weights(k)
    predicted = 0
    for u in range(1,2*count,2):
        parity = 0
        for r,w in enumerate(weights):
            if w:
                parity ^= paths(u<<D,r)
        predicted |= parity<<u
    result = original_coordinates(predicted,count)
    for b in range(D):
        residue = 0
        for r,w in enumerate(weights):
            product = all(((b^(b>>1)^(r>>1))>>j)&1 for j in range(k) if (r>>j)&1)
            require(product==bool(comb(b+r,2*r)%2),"Lucas evaluation")
            residue ^= w*product
        require(residue==norm_parity(2*b+1),"residue transfer")
    paths.cache_clear()
    return result


def solve_small(k, count, prefix=False):
    # Dense linear algebra on floor(a*b/M) plus sum g = 0.
    # This avoids cyclic inversion and powers of 5.
    D = 1<<k
    rows = [(1<<D)-1]
    for a in range(3,2*D,2):
        row = sum(((a*(2*j+1)//(4*D))&1)<<j for j in range(D))
        residue = norm_parity(a)
        if prefix:
            for n in range(a-2*(2*D-a),0,-2*(2*D-a)):
                residue ^= norm_parity(n)
        rows.append(row|(residue<<D))
    for j in range(D):
        pivot = next(i for i in range(j,D) if (rows[i]>>j)&1)
        rows[pivot],rows[j] = rows[j],rows[pivot]
        for i in range(D):
            if i!=j and (rows[i]>>j)&1:
                rows[i] ^= rows[j]
    g = sum((row>>D)<<j for j,row in enumerate(rows))
    result = 0
    for j in range(count):
        u = 2*j+1
        for d in range(1,u+1,2):
            if u%d==0:
                b = d%(4*D)
                result ^= ((g>>(min(b,4*D-b)//2))&1)<<j
    return g,result


def check(prefix=False):
    rows = []
    count = 64
    for k in range(1,7):
        g,predicted = solve_small(k,count,prefix)
        verify = direct_prefix if prefix else direct
        require(predicted==verify(k,count),"direct path mismatch")
        rows.append(dict(k=k, kernel=g, coefficients=predicted, positions=count))
    return rows


if __name__=="__main__":
    print(check())
    print(check(prefix=True))
