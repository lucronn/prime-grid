"""Mixed linear products on quadratic components and a shallow supply census."""

from collections import Counter
from itertools import combinations_with_replacement, product
from math import prod
from random import Random

from flint import fmpz, nmod_mat, nmod_poly
import numpy as np

from gfn_discovery_split_trinomials import D0


FIRST, LAST = 912_988, 1_260_512
COEFFICIENTS = range(4,257,4)


def rank_controls():
    tested = products = exact = 0
    for p in (3,5,7):
        # A normalized pair gives a symmetric matrix for twice the product.
        forms = [(0,)*i+(1,)+tail for i in range(4)
                 for tail in product(range(p),repeat=3-i)]
        records = []
        for u,v in combinations_with_replacement(forms,2):
            products += 1
            h = [(x*v[0]+y*u[0])%p for x,y in zip(u,v,strict=True)]
            h.extend((u[i]*v[3]+v[i]*u[3])%p for i in range(1,4))
            if all((u[i]*v[j]+v[i]*u[j])%p==h[i+j] for i,j in ((1,1),(1,2),(2,2))):
                records.append((h,u==v))
        for a,b in product(range(p),repeat=2):
            _, factors = nmod_poly([b,0,a,0,1],p).factor()
            possible = sum(g.degree()*min(e,2//g.degree()) for g,e in factors)
            linear = sum(g.degree()==1 for g,_ in factors)
            mixed, squares = [], []
            for h,single in records:
                if all((h[i+4]+a*h[i+2]+b*h[i])%p==0 for i in range(3)):
                    mixed.append(h[:4])
                    if single:
                        squares.append(h[:4])
            assert (nmod_mat(mixed,p).rank() if mixed else 0)==possible
            assert (nmod_mat(squares,p).rank() if squares else 0)==linear
            tested += 1
            exact += possible==4
    print("Quartics, pairs of forms and four-product rings",tested,products,exact)


def square_component(image, factor, p):
    if factor.degree()==1:
        return image**2
    assert factor.degree()==2
    half = int(factor[1])*pow(2,-1,p)%p
    delta = (half*half-int(factor[0]))%p
    assert pow(delta,(p-1)//2,p)==p-1
    v = int(image[1])
    u = (int(image[0])-half*v)%p
    # In the basis 1, Z+half, only these two products depend on both inputs.
    cross = u*v
    joined = (u+v)*(u+delta*v)
    return nmod_poly([(joined+(2*half-1-delta)*cross)%p, 2*cross%p],p)


def check_small():
    rng = Random(20261221484)
    rings = checks = damaged = quadratics = 0
    for d in (4,8,16,32):
        for p in range(3,180,2):
            if (p+1)%d or not fmpz(p).is_prime():
                continue
            for a in range(4,33,4):
                if pow(a*a-4,(p-1)//2,p)!=1:
                    continue
                gap = [0]*(d-1)
                f = nmod_poly([1,*gap,a,*gap,1],p)
                _, factors = f.factor()
                basis = []
                for g, e in factors:
                    assert e==1 and g.degree() in (1,2)
                    quadratics += g.degree()==2
                    other = f//g
                    one, inverse, _ = other.xgcd(g)
                    assert one==1
                    basis.append((g,(other*inverse)%f))
                assert sum(g.degree() for g,_ in basis)==2*d
                rings += 1
                for _ in range(6):
                    v = nmod_poly([rng.randrange(p) for _ in range(2*d)],p)
                    control = (v*v)%f
                    recovered = nmod_poly([],p)
                    for g, projector in basis:
                        value = square_component(v%g,g,p)
                        assert value==control%g
                        recovered += value*projector
                    assert recovered%f==control
                    checks += 1
                    damaged += (recovered+basis[-1][1])%f!=control
    assert checks==damaged and quadratics>0
    print("Rings, quadratic components, full squares and detected mutations",
          rings,quadratics,checks,damaged)


def support():
    fields = [k*D0-1 for k in range(129,513) if fmpz(k*D0-1).is_prime()]
    selected = []
    counts = []
    signed = []
    # The high coefficient of the second test vector forces at least three fields.
    minimum = 2*(D0-1)*(FIRST//2-1)**2*(4**2-1)
    assert minimum>2**64
    maximum = 2*(2*D0)*LAST**2*(256+256**2)
    assert maximum<2**90
    for a in COEFFICIENTS:
        assert (a+2)%4==2
        eligible = [p for p in fields if pow(a*a-4,(p-1)//2,p)==1]
        counts.append(len(eligible))
        signed.append(sum(p<2**31 for p in eligible))
        if len(eligible)>=3:
            assert prod(eligible[:3])>maximum
            selected.append(a)
    print("Prime fields, supported coefficients, min/max fields, signed minimum",
          len(fields),len(selected),min(counts),max(counts),min(signed))
    print("Required product, low and high bounds",minimum,maximum)
    return selected


def census(selected):
    # For fixed x and prime p, only one residue class of A can give zero.
    amount = (LAST-FIRST)//2+1
    small = [p for p in range(3,258,2) if fmpz(p).is_prime()]
    masks = {a: np.ones(amount,dtype=np.bool_) for a in selected}
    removals = Counter()
    for p in small:
        rows = [[] for _ in range(p)]
        for i in range(p):
            x = (FIRST+2*i)%p
            if x:
                power = pow(x,D0,p)
                rows[-(power+pow(power,-1,p))%p].append(i)
        for a, mask in masks.items():
            for i in rows[a%p]:
                hit = mask[i::p]
                removals[p] += int(np.count_nonzero(hit))
                hit[:] = False
    kept = {a:int(np.count_nonzero(mask)) for a,mask in masks.items()}
    survivors = sum(kept.values())
    raw = amount*len(selected)
    assert sum(removals.values())+survivors==raw
    print("Raw, removed, remaining",raw,raw-survivors,survivors)
    print("Counts per coefficient, min/max",min(kept.values()),max(kept.values()))
    print("First six removal counts",[(p,removals[p]) for p in small[:6]])
    rng = Random(20261221257)
    for _ in range(2048):
        i = rng.randrange(amount)
        a = rng.choice(selected)
        x = FIRST+2*i
        assert masks[a][i]==all((pow(x,2*D0,p)+a*pow(x,D0,p)+1)%p for p in small)
    print("Shallow supply threshold",survivors>1_619_814)
    return masks


def extend(masks):
    """After 257 each nonzero x modulo p can eliminate at most one coefficient."""
    coefficients = np.array(list(masks),dtype=np.intp)
    discriminants = (coefficients//2)**2-1
    for p in range(259,65537,2):
        if not fmpz(p).is_prime():
            continue
        x = np.arange(p,dtype=np.intp)
        square = x*x%p
        roots = np.full(p,-1,dtype=np.intp)
        roots[square] = x
        t = roots[discriminants%p]
        valid = t>=0
        hit = np.zeros(p,dtype=np.int16)
        a = coefficients[valid]
        for sign in (-1,1):
            hit[(sign*t[valid]-a//2)%p] = a

        # Compose the squaring map along 1, 2, 3, 5, 10, 20, 23.
        twice = square[square]
        three = twice[square]
        five = three[twice]
        ten = five[five]
        twenty = ten[ten]
        labels = hit[twenty[three]]
        for residue in np.flatnonzero(labels):
            first = (int(residue)-FIRST)*((p+1)//2)%p
            masks[int(labels[residue])][first::p] = False
        if p in (4093,65521):
            total = sum(int(np.count_nonzero(mask)) for mask in masks.values())
            print("Through",p,"survivors, threshold",total,total>1_619_814)
    print("Best A and count",max(((a,int(mask.sum())) for a,mask in masks.items()),
                                key=lambda pair: pair[1]))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable mixed product checks")
    rank_controls()
    check_small()
    extend(census(support()))
