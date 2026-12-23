"""Certify a lower gap for the saved labels using only 192 leading bits per multiplier."""
from itertools import combinations
from math import gcd
from random import Random

from flint import ctx
from grid_radial_theta import CAP, PERIOD, WORD, load_grid


def minimum(x,y,limit):
    """Minimum |a*x-b*y| for 1<=a<=limit and arbitrary integer b, with 0<x<=y."""
    assert 0<x<=y and limit>0
    # Store (a,b,remainder) for two adjacent Euclidean convergents.
    old = (0,-1,y)
    cur = (1,0,x)
    while cur[2]:
        quotient = old[2]//cur[2]
        nxt = tuple(p-quotient*q for p,q in zip(old,cur,strict=True))
        if abs(nxt[0])>limit:
            break
        old,cur = cur,nxt
    a,b,residue = cur
    assert a*x-b*y==residue and abs(a)<=limit
    if not residue:
        return 0
    c,d,other = nxt
    assert c*x-d*y==other and 0<=other<residue
    assert abs(a*d-b*c)==1 and a*c<0 and abs(c)>limit
    # Integer combinations with opposite coefficient signs and a nonzero
    # second coefficient exceed limit. Matching signs add the remainders.
    return residue


def controls():
    rng = Random(395837441)
    for _ in range(5000):
        y = rng.randrange(1,1<<30)
        x = rng.randrange(1,y+1)
        limit = rng.randrange(1,100)
        actual = min(min(a*x%y,(-a*x)%y) for a in range(1,limit+1))
        assert minimum(x,y,limit)==actual
        assert minimum(x,y,y//gcd(x,y))==0
    print("Brute force and exact ratio cases",10000)


def spacing():
    q,shared,_ = load_grid()
    m = shared.span.bit_length()-192
    start = int(shared.start>>m)
    span = int(shared.span>>m)
    prefixes = []
    for h,d in shared.corrections:
        assert 0<=h<=shared.scale and 0<=d and d.bit_length()<m
        prefixes.append((start+h*span)//shared.scale)
    # Each k/2^m lies in [prefix,prefix+4) by the three discarded tails,
    # h<=V and final integer division. The adjustment per label is <2^m.
    assert (4*CAP*PERIOD*(1+CAP*WORD)).bit_length()<m
    ordered = sorted(prefixes)
    gaps = [minimum(x,y,CAP) for x,y in combinations(ordered,2)]
    delta = min(ordered[0],min(gaps))-8*CAP-2
    assert delta>0
    # n difference >=2q * delta * 2^m. Replace q by its leading 192 bits.
    drop = q.bit_length()-192
    mantissa = 2*int(q>>drop)*delta
    gap_bits = m+drop+mantissa.bit_length()-1
    assert gap_bits>332_192_740
    print("Row pairs, prefix offset, minimum integer remainder",len(gaps),m,min(gaps))
    print("Minimum log2 spacing lower bounds, n and (n-5)/8",gap_bits,gap_bits-3)
    print("Compiled outer-loop count power lower bound for all surviving windows",
          166_096_403+(9_975_704).bit_length()-1)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    controls()
    spacing()
