"""Primitive parity and integer null normals for the prime address rows."""
from itertools import product
from math import gcd, isqrt, prod
from time import process_time

from flint import ctx, fmpq, fmpq_mat, fmpz

METRIC = fmpq_mat([[1, 0, 0], [0, 3, 0], [0, 0, -3]])


def normals(x, y, z, X):
    """Return the two primitive isotropic normals by increasing last entry."""
    n = (x*x+3*y*y)//4
    assert x*x+3*y*y-3*z*z == X*X
    assert gcd(x, y) == 2 and gcd(2*n, X*z) == 1
    rays = []
    for sign in (1, -1):
        raw = (3*(z*x+sign*X*y), 3*z*y-sign*X*x, 4*n)
        common = gcd(*raw)
        ray = tuple(a//common for a in raw)
        a, b, c = ray
        assert c % 2 == 0 and a*a+3*b*b == 3*c*c
        assert a*x+3*b*y == 3*c*z
        assert all((z*r-c*p) % X == 0 for r,p in zip(ray, (x,y,z)))
        rays.append(ray)
    (a,b,c), (i,j,k) = sorted(rays, key=lambda r: r[2])
    assert c*k == 4*n and gcd(c//2,k//2) == 1
    assert a*i+3*b*j-3*c*k == -6*X*X
    return (a,b,c), (i,j,k)


def representations(X, z):
    """Enumerate positive representatives, including imprimitive controls."""
    n = (X*X+3*z*z)//4
    primitives = {}
    raw = 0
    for b in range(1, isqrt(n//3)+1):
        square = n-3*b*b
        a = isqrt(square)
        if a*a != square:
            continue
        raw += 1
        if gcd(a,b) > 1:
            continue
        point = (2*a,2*b,z)
        small, large = normals(*point,X)
        d = small[2]//2
        assert d not in primitives
        primitives[d] = (point,small,large)
    factors = [(int(p),e) for p,e in fmpz(n).factor()]
    assert all(p % 3 == 1 for p,_ in factors)
    expected = {1}
    for p,e in factors:
        expected |= {d*p**e for d in expected}
    assert set(primitives) == {d for d in expected if d*d < n}
    assert raw*2 == prod(e+1 for _,e in factors)
    assert len(primitives) % 2 == fmpz(n).is_prime()
    x,y,_ = primitives[1][0]
    assert 2*z in (abs(x-y), x+y)
    return primitives,raw


def pairing(left, right, X, u, v, w, ratio, exchange):
    """Construct a rational isometry from its action on an orthogonal plane."""
    src = fmpq_mat(list(left)).transpose()
    q, first, second = right
    if exchange:
        first, second = second, first
    dst = fmpq_mat([q, tuple(ratio*c for c in first),
                       tuple(c/ratio for c in second)]).transpose()
    matrix = dst*src.inv()
    assert matrix.transpose()*METRIC*matrix == METRIC and matrix*src == dst
    H = int(matrix.numer_denom()[1])
    assert H % (int(ratio.numerator)*int(ratio.denominator)) == 0
    scale = int(ratio*H)
    d,f = left[1][2]//2, right[1][2]//2
    if exchange:
        delta = H*u*u*d*f-3*scale*v*w
        k,remainder = divmod(delta,X)
        assert remainder == 0
        assert (3*scale**2*w*w*u*u+(2*k-3*scale*v*w)**2) % d == 0
    else:
        delta = H*w*d-scale*v*f
        k,remainder = divmod(delta,X)
        assert remainder == 0
        assert (scale**2*f*f*u*u+3*(2*k-scale*v*f)**2) % d == 0
        if k == 0:
            assert H % (v*w*d*f) == 0
    return H


def reduced():
    v,w = 7,13
    primes = labels = points = false_hits = maps = 0
    for depth,u in product((6,7),range(41,82,2)):
        Y = 3**depth
        X = u*Y-2
        if (u*u+3*w*w)//4+u+1 >= Y:
            continue
        pair = [(X*X+3*(Y*t)**2)//4 for t in (v,w)]
        if gcd(prod(pair),2*3*5*7*11*13) > 1:
            continue
        left,right = [representations(X,Y*t) for t in (v,w)]
        for n,(entries,raw) in zip(pair,(left,right)):
            labels += 1
            points += len(entries)
            primes += fmpz(n).is_prime()
            false_hits += (raw % 2 != len(entries) % 2)
        for (d,src),(f,dst) in product(left[0].items(),right[0].items()):
            exact = pairing(src,dst,X,u,v,w,fmpq(w*d,v*f),False)
            if depth == 6 and u == 43 and d > 1 and f > 1:
                print("Free pair d, f, H, H/(vwdf)",d,f,exact,exact//(v*w*d*f))
            for exchange in (False,True):
                for ratio in (fmpq(-1),fmpq(2,3)):
                    pairing(src,dst,X,u,v,w,ratio,exchange)
            maps += 5
    assert false_hits > 0 and primes > 0
    print("Labels, primes, primitive points, uncorrected errors, isometries",
          labels,primes,points,false_hits,maps)


def bounds():
    """Verify the margins using only certified bit lengths of the address scale."""
    B = 76_000_000
    assert B < 2**27 and 3*B**3 < 2**81
    assert 12*2**12910 < 2**12914
    # X > 2^166096406 by Y >= 2^166083497 and u > 2^12910.
    lower_X = 166083497+12910-1
    scale,u = 81,12914
    assert lower_X-1-scale-2*u >= 166070496
    assert lower_X-2-6*scale-27-2*u > 2*55339550
    assert lower_X-6-3*scale-6*u > 3*55339550
    # With the project scale N < 2^332192830 and 3^a > 2^111276678.
    assert 3*(111276678-2) > 332192830
    assert 2*83035248 == 166070496
    print("Cross-address bound through denominator", B**3)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    bounds()
    reduced()
    print("CPU seconds",round(process_time()-start,4))
