"""All rank choices in a single label interval, using a six-variable gate."""

from collections import Counter
from decimal import Decimal as D
from itertools import combinations, product
from math import gcd, prod

import prime_norm_window_wheel_sharedunit as base
from prime_norm_window_wheel_skipblocks import low_root, norm


V_BITS = 110_730_935
K = 2*V_BITS-base.high.prefix.M_BITS
N = base.high.line.W-base.high.prefix.S-K
G = 16
H = 488726
SEED = N-base.P_LO+128
PANELS = G*H


def pair_laws():
    cases = 0
    for period in (7,11,49):
        for i,j in combinations(range(5),2):
            pairs = {((a+d*i) % period,(a+d*j) % period)
                     for a,d in product(range(period),repeat=2)}
            assert len(pairs) == period**2
            cases += 1
        for d in range(period):
            chosen = {(3+i*d) % period for i in range(5)}
            assert len(chosen) == (5 if d else 1)
    for period,gap in ((8,2),(9,3)):
        assert len({(a,(a+gap*d) % period)
                    for a,d in product(range(period),repeat=2)}) < period**2
    assert gcd(7,49) > 1 and len({7*i % 49 for i in range(5)}) == 5
    print("pairs",cases,"failed periods 8 and 9, nonunit slope 7")


def basis(slope, modulus, weight):
    def dot(a,b):
        return 2*a[0]*b[0]+weight*a[1]*b[1]
    a,b = (modulus,0),(slope,1)
    while True:
        if dot(a,a) > dot(b,b):
            a,b = b,a
        length = dot(a,a)
        if 2*abs(dot(a,b)) <= length:
            break
        factor = (2*dot(a,b)+length)//(2*length)
        b = (b[0]-factor*a[0],b[1]-factor*a[1])
    if a[0]*b[1]-a[1]*b[0] < 0:
        b = (-b[0],-b[1])
    assert a[0]*b[1]-a[1]*b[0] == modulus
    return (*a,*b)


def enumerate_box(bounds, sample):
    """List witnesses using disjoint first-difference boxes."""
    calls = 0
    pending = [bounds]
    seen = set()
    while pending:
        box = pending.pop()
        calls += 1
        witness = sample(box)
        if witness is None:
            continue
        assert witness not in seen
        seen.add(witness)
        prefix = []
        children = []
        for j,(x,(lo,hi)) in enumerate(zip(witness,box)):
            if lo < x:
                children.append(tuple(prefix)+((lo,x-1),)+box[j+1:])
            if x < hi:
                children.append(tuple(prefix)+((x+1,hi),)+box[j+1:])
            prefix.append((x,x))
        children.sort(key=lambda child: prod(hi-lo+1 for lo,hi in child), reverse=True)
        pending.extend(children)
    assert calls <= 1+2*len(bounds)*len(seen)
    return seen, calls


def partition(bounds, answers):
    """Small membership-list oracle. No production solver is timed here."""
    def sample(box):
        return next((point for point in answers
                     if all(l <= x <= h for x,(l,h) in zip(point,box))),None)

    seen, calls = enumerate_box(bounds, sample)
    assert seen == set(answers)
    return calls


def mini():
    stats = Counter()
    for u,period,weight in product((16,32),(7,11),(2,9)):
        r, prime, ranks = 2,5,5
        v = u*r
        basepoint = 3*v*v+17+u
        for z0 in range(u):
            n0 = low_root(basepoint-z0*(9*z0-2),u.bit_length()-1)
            alpha, beta = 4*n0+1,18*z0-2
            inv = pow(alpha,-1,u)
            p,q,s,t = basis(-beta*inv % u,u,weight)
            off = ((basepoint-norm(n0,z0))//u)*inv
            a = (t*off+u//2) % u-u//2
            c = (-q*off+u//2) % u-u//2
            x0,y0 = n0+a*p+c*s,z0+a*q+c*t
            constant = (norm(x0,y0)-basepoint)//(u*u)
            bx = ((4*x0+1)*p+(18*y0-2)*q)//u
            by = ((4*x0+1)*s+(18*y0-2)*t)//u
            xx,xy,yy = 2*p*p+9*q*q,4*p*s+18*q*t,2*s*s+9*t*t
            unit = 1+z0%4
            offset = ((unit-17-72*basepoint)*pow(72*v*v,-1,prime)) % prime
            seed, slope = (z0+4) % period,(3*z0+2) % period
            targets = [offset+prime*((seed+slope*i)%period) for i in range(ranks)]
            assert all((17+72*(basepoint+v*v*w))%prime == unit for w in targets)
            index = {}
            for i,target in enumerate(targets):
                index.setdefault(target,[]).append(i)
            size = 2 if z0 < 3 else 1
            bounds = ((-size,size),(-size,size),(0,size**2),(-size**2,size**2),
                      (0,size**2),(0,ranks-1))
            answers, expected, got = [],set(),set()
            mod = r*r*prime*period
            for x,y in product(range(-size,size+1),repeat=2):
                n,z = x0+u*(p*x+s*y), y0+u*(q*x+t*y)
                actual = norm(n,z)
                assert actual == basepoint+u*u*(constant+bx*x+by*y+xx*x*x+xy*x*y+yy*y*y)
                for i,w in enumerate(targets):
                    if actual == basepoint+v*v*w:
                        expected.add((x,y,i))
            for x,y,sq,cross,sy in product(*(range(a,b+1) for a,b in bounds[:5])):
                value = constant+bx*x+by*y+xx*sq+xy*cross+yy*sy
                stats["spatial"] += 1
                word, rem = divmod(value % mod, r*r)
                if rem or word not in index:
                    continue
                for i in index[word]:
                    assert (value-r*r*(offset+prime*(seed+i*slope))) % mod == 0
                    if not 0 <= value < mod:
                        stats["missing clip"] += 1
                        continue
                    answers.append((x,y,sq,cross,sy,i))
                    if (sq,cross,sy) == (x*x,x*y,y*y):
                        got.add((x,y,i))
                    else:
                        stats["wrong monomial"] += 1
            assert expected == got
            stats["boxes"] += 1
            stats["outputs"] += len(answers)
            stats["sites"] += len(got)
            stats["calls"] += partition(bounds,answers)
    assert stats["wrong monomial"] and stats["missing clip"] and stats["sites"]
    clustered = list(product((0,1),repeat=6))
    print("box checks",dict(stats),"clustered calls",partition(((-1,2),)*6,clustered))


def constants():
    assert (K,N) == (1907,110730928)
    assert 2*base.high.line.R-4-3*V_BITS == -1
    assert 2*base.P_HI+3-N < -13925084
    assert D("1.071").sqrt()/12+D(2)**-50 < D(3).sqrt()/20
    assert PANELS < 2**23
    assert (2*base.high.line.R*D(2).log10()+D("1.071").log10()) < 100000000
    for area,thin,minimum,power in ((D(1),256,44,11),(3/D(2).sqrt(),1024,83,15)):
        assert D(".4")*thin*D(3).sqrt()/(4*area) > minimum
        f = 1+D(".5")/minimum
        upper = (2*f+1/D(minimum))**2*(f*f+D(1)/minimum**2)**2
        upper *= (2*f*f+D(1)/minimum**2)*(D(".08")/area)**4
        assert upper < D(2)**-power
        bound_y = int(D(".4")*thin/(2*area)+D(".5"))
        print("box coefficient",f"{upper:.12g}","threshold",thin,"thin |Y|",bound_y)
        for risk in (32,22):
            results = []
            for b in range(11073080,11073091):
                # One 2^(-2b) low class, then one of at most H high words.
                assert V_BITS-b < 110730963 <= 2*(V_BITS-b)
                assert 2*(V_BITS-b) <= base.high.prefix.M_BITS
                ratio = D(2)**(23+4-power+10*b-N+risk)
                assert 12*b+45 < 2**27
                results.append((b,V_BITS-b,ratio))
            for name,factor in (("bisect",2**28),("split",12),("minimize",1)):
                b,u,ratio = max(row for row in results if row[2]*factor <= 1)
                print("risk",risk,name,b,u,"calls/U",float(16+factor*ratio))
                if name == "split":
                    steps = (16+factor*ratio)*D(2)**(u-99657852)
                    print("vs old queries",f"{100*(1-steps/15):.6f}",f"{15/steps:.6f}")


def crossing():
    for cap in (base.FIXED,6*base.high.GAIN_HI/((N-base.P_HI-1)*base.high.line.LN2)):
        for risk in (32,22):
            loss = base.BASE+D(2)**-risk-D(2)**-32+D(2)**-110
            def chance(g,h):
                score = h*base.LOW*(1-(h-1)*cap/2)
                return min(D(2)/3,1-(1-score)**g)-loss-g*h*base.DEBIT
            lo,hi = 0,base.high.line.N
            while hi-lo > 1:
                mid = (lo+hi)//2
                if chance(G,mid) < D(".5"):
                    lo = mid
                else:
                    hi = mid
            assert chance(15,base.high.line.N) < D(".5")
            assert chance(G,lo) < D(".5") <= chance(G,hi)
            print("BT",f"{cap:.12g}","risk",risk,lo,hi,
                  *(f"{chance(G,h):.14f}" for h in (lo,hi,H)))
    room, old, powers = base.costs(G,H,1)
    tape = (base.high.prefix.S+G*(K+2*SEED+base.RANDOM_UNIT)+7)//8
    room += D(old-tape)*(D(1)/10**9+D(1)/base.high.line.TRANSPORT)
    print("tape",tape,"room",f"{room:.6f}","s/rank",f"{room/PANELS:.10f}",
          "proof",f"{powers:.6f}")


if __name__ == "__main__":
    pair_laws()
    mini()
    constants()
    crossing()

