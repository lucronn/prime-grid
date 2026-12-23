"""Integer safety and independent octet checks for the running-dot terminal."""
from collections import Counter
from itertools import product
from random import Random

import gfn_fourth_anchor_bound as ref
from gfn_discovery_rotated_carry import K, LIMIT, ORDER, R, RADICES, VARIABLE, fold, mont
from gfn_half_fold_check import signed
from gfn_skip_middle_cut import root, times


def envelope(q, anchor):
    ref.bounds(q,True)
    dots = ref.dot_bounds(q)
    delta = abs(R-4*q)
    assert delta<LIMIT
    largest = running = 0
    for indices in (range(anchor-1,-1,-1),range(anchor,7)):
        acc = 0
        for i in indices:
            raw = dots[i]+acc
            largest = max(largest,raw)
            acc = R-1+delta*((raw+R-1)//R)
            running = max(running,acc)
    last = dots[7]+acc
    largest = max(largest,last)
    assert max(largest,running)<1<<63
    assert max(running,last)+LIMIT*q<1<<63
    prefix = (running+LIMIT*q)//R
    tail = (last+LIMIT*q)//R
    total = tail+(prefix if anchor else 0)
    assert 2*prefix<LIMIT and total<LIMIT
    correction = (LIMIT*q+total*(q//2))//R
    folded = K//2+2*abs(q-K)
    before = 2*correction+(folded if anchor else 0)
    after = 2*prefix+folded
    assert max(before,after)<LIMIT
    return largest,running,prefix,tail,total,before,after


def finish(value,q):
    # Compare the actual two high-word subtractions with a modular oracle.
    assert -(1<<63)<=value<1<<63
    k = signed(value*(2-q))
    z = (value>>32)-((k*q)>>32)
    numerator = value-q*k
    assert abs(numerator)<1<<63 and numerator==R*z
    assert abs(z)<LIMIT and z==mont(value,q)
    return z


def advance(raw,q):
    assert abs(raw)<1<<63
    t = (raw & (R-1))+(raw>>32)*(R-4*q)
    assert (t-raw)%q==0 and abs(t)<1<<63
    return t


def child(row,q,anchor,damage):
    offsets = [0]*8
    left = right = 0
    for i in range(anchor-1,-1,-1):
        left = advance(left+row[i],q)
        offsets[i] = finish(left,q)
    for i in range(anchor,8):
        offsets[i] = -finish(right,q)
        if i==7:
            right = row[i] if damage else row[i]+right
        else:
            right = advance(right+row[i],q)
    total = offsets[0]+finish(right,q)
    assert abs(total)<LIMIT
    if not damage:
        assert (total*R-sum(row))%q==0
        for i, offset in enumerate(offsets):
            assert (R*offset-sum(row[:anchor])+sum(row[:i]))%q==0
    return total, offsets


def fused(dots,v,w,q,anchor,damage=False):
    children = []
    for row,t in zip(dots,(v,-v),strict=True):
        total, offsets = child(row,q,anchor,damage)
        correction = times(total,t*pow(t-1,-1,q)%q,q,True)
        children.append((correction,offsets))
    (dx,x),(dy,y) = children
    outputs = []
    for sign in (1,-1):
        constant = fold(dx+sign*dy-fold(x[0]+sign*y[0],q),q)
        outputs.append([constant+a+sign*b for a,b in zip(x,y,strict=True)])
    return ref.joined(*outputs,w,q)


def physical(values,w,q,sign):
    """Triangular implementation versus the 64 ordered products."""
    wrapped = {j:times(sign*values[j],w,q,True) for j in range(4,8)}
    row = [0]*8
    for i,x in enumerate(values):
        for j in range(i,8):
            y = values[j] if i+j<8 else wrapped[j]
            row[(i+j)%8] += (x if i==j else 2*x)*y
    for i,cap in enumerate(ref.dot_bounds(q)):
        ordered = sum(values[j]*values[(i-j)%8]*(1 if j<=i else sign*w) for j in range(8))
        assert abs(row[i])<=cap and (row[i]-ordered)%q==0
    return row


def main():
    rng = Random(2026122323)
    for anchor in (4,0):
        stats = Counter()
        bounds = [envelope(q,anchor) for q in VARIABLE]
        print("Anchor, raw, shortened, prefix, last, total, before fold, join",
              anchor,*map(max,zip(*bounds,strict=True)))
        for q in VARIABLE:
            omega = root(q,ORDER)
            h = q//2
            for signs in product((-1,1),repeat=8):
                child([s*d for s,d in zip(signs,ref.dot_bounds(q),strict=True)],q,anchor,False)
                stats["signed corners"] += 1
            for radix in RADICES:
                for exponent in (1,3,17,ORDER-1):
                    w = pow(omega,exponent,q)
                    v = w*pow(radix,-8,q)%q
                    assert v not in (1,q-1)
                    unit = ([0]*5+[R,0,0],[0]*8)
                    assert ref.matches(unit,fused(unit,v,w,q,anchor),w,q,v)
                    assert not ref.matches(unit,fused(unit,v,w,q,anchor,True),w,q,v)
                    stats["rejected missing carry"] += 1
                    for dots in ref.vectors(q,rng):
                        assert ref.matches(dots,fused(dots,v,w,q,anchor),w,q,v)
                        stats["raw pairs"] += 1
                    for n in range(20):
                        rows = [[rng.randint(-h,h) for _ in range(8)] for _ in range(2)]
                        if n<4:
                            rows = [[h*(-1)**(i*(n//2)+j*(n%2)) for i in range(8)] for j in range(2)]
                        dots = [physical(x,w,q,s) for x,s in zip(rows,(1,-1),strict=True)]
                        result = fused(dots,v,w,q,anchor)
                        assert ref.matches(dots,result,w,q,v)
                        stats["physical pairs"] += 1
                        stats["altered representatives"] += result!=ref.rotate(dots,v,w,q)
        print(dict(stats))
        assert stats["physical pairs"]==3200 and stats["rejected missing carry"]==160


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable the integer checks")
    main()
