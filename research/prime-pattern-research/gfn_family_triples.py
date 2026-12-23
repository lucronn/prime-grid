"""Integer checks for consecutive shared transitions of three generalized Fermat lanes."""

from collections import Counter
from itertools import combinations, permutations, product
from math import gcd, prod

from gfn_discovery_parity_grid import HIGH, LOW, N, VARIABLE
from gfn_family_power import CORE


def bounds():
    assert N == 2**21 and 2**158 < LOW < HIGH < 2**159 and LOW > 638 * 2**149
    assert all(q > 3 for q in VARIABLE)
    assert prod(q for q in VARIABLE if CORE % q == 0) == CORE
    # Clear both denominators in the mean absolute value bound.
    c = LOW
    average = 2*180**2*1449*c*(c-1) + 3*(180**3//4)*N*c*c
    assert 1449**2 > N
    assert average + 360*(c-1)**2 < 2**44*(c-1)**2
    assert 2**44*360**2 + 3*N*2**88*360 < LOW-1
    assert (27**32) > 2**(44*2+64)  # (3 sqrt(3)/2)^32 > 2^44
    assert 638**2*N < 2**40 and 3**16 > 2**20 and 638**2*33 < 2**32
    # Check every possible offset triple including even multipliers outside the grid.
    ds = range(458,639,2)
    span = max((b-a)*(c-b)*(c-a) for a,b,c in combinations(ds,3))
    assert span == 180**3//4
    print("Mean bound plus denominator, lift bits, span product",
          average/(LOW-1)**2+360, (2**44*360**2+3*N*2**88*360).bit_length(), span)


def sparse(terms):
    """Collect signed powers of J, reducing J^N to -1."""
    result = Counter()
    for k, x in terms:
        wraps, index = divmod(k, N)
        result[index] += -x if wraps % 2 else x
    return {k:v for k,v in result.items() if v}


def square(x, shift=0):
    return sparse((i+j+shift, a*b) for i,a in x.items() for j,b in x.items())


def physical():
    # All vectors below obey the digit caps. No large modulus is formed.
    for d in (490, 500, 508):
        assert LOW < d*CORE < HIGH and gcd(3,d*CORE) == 1
    m = N//4
    lam = {m:350, 3*m:-350}
    assert square(lam) == {0:490*500}
    x = {0:1, m-1:350*CORE, 3*m-1:-350*CORE}
    z = {0:990, m:700, 3*m:-700}
    assert max(map(abs, x.values())) < 490*CORE and max(z.values()) < 490*CORE
    y = sparse([(i, CORE*a) for i,a in z.items()]+[(i,-a) for i,a in square(x,1).items()])
    # -J^-1 (J-490 S)(J-500 S) vanishes in exactly the two specified lanes.
    assert y == sparse([(1,-1),(0,990*CORE),(-1,-490*500*CORE**2)])
    assert x[0] % CORE and (508-490)*(508-500) < 2*N+1
    a = {0:1, N//2:1}
    peaks = []
    for _ in range(5):
        a = square(a,1)
        peaks.append(max(map(abs, a.values())))
    assert peaks == [2,4,16,256,65536]
    print("Two-lane counterexample and aligned coefficient peaks", peaks)


def turn(x, r=1):
    """Gaussian integers for the independently enumerated N=2 controls."""
    a,b = x
    return ((a,b),(-b,a),(-a,-b),(b,-a))[r%4]


def scale(m, x):
    return m*x[0], m*x[1]


def sub(x, y):
    return x[0]-y[0], x[1]-y[1]


def multiply(x, y):
    return sub(scale(x[0], y), scale(-x[1], turn(y)))


def divide(x, n):
    assert all(t % n == 0 for t in x)
    return x[0]//n, x[1]//n


def evaluate(x, c):
    return (x[0]+c*x[1]) % (c*c+1)


def numerator(s, ds, turns, x, z, a):
    """Recover the three carries, then compute H and W from their differences."""
    carries = []
    for d,r in zip(ds,turns,strict=True):
        c = d*s
        y = sub(scale(s,turn(z,r)), scale(a,turn(multiply(x,x))))
        q = divide(multiply((-c,-1),y), c*c+1)
        assert multiply((-c,1),q) == y
        carries.append(q)
    j,i,k = ds
    _,r,t = turns
    u,v = i-j,k-j
    e = (1,0)
    h = sub(scale(v,sub(turn(e,r),e)), scale(u,sub(turn(e,t),e)))
    assert (h == (0,0)) == (r == t == 0)
    if not any(h):
        return None
    p = divide(sub(carries[1],carries[0]),s)
    q = divide(sub(carries[2],carries[0]),s)
    hz = sub(scale(v,multiply((-i*s,1),p)), scale(u,multiply((-k*s,1),q)))
    assert hz == multiply(h,z)
    w = scale(u*v,turn(sub(q,p)))
    assert evaluate(w,j*s) == j*evaluate(hz,j*s) % ((j*s)**2+1)
    # In Z[i] the 2-adic valuation equals half that of the squared modulus.
    def twos(b):
        norm = b[0]**2 + b[1]**2
        return (norm & -norm).bit_length()-1

    if any(w):
        assert twos(w) >= twos(h)+2
    return w,h


def bounded():
    s = 5
    results = Counter()
    for j in (2,4,6,8):
        c = j*s
        modulus = c*c+1
        by_value = {}
        for x in product(range(-c,c+1),repeat=2):
            by_value.setdefault(s*evaluate(x,c) % modulus,[]).append(x)
        options = [(d,r) for d in range(j+2,14,2) for r in range(4)]
        lookup = {}
        for d,r in options:
            q = d*s
            lookup[d,r] = {}
            for zs in by_value.values():
                for z in zs:
                    lookup[d,r][z] = s*evaluate(turn(z,r),q) % (q*q+1)
        for xs in by_value.values():
            for x in xs:
                if not any(x):
                    continue
                for a in (1,3):
                    targets = {}
                    for d in range(j+2,14,2):
                        q = d*s
                        targets[d] = a*q*evaluate(x,q)**2 % (q*q+1)
                    for z in by_value.get(a*c*evaluate(x,c)**2 % modulus, ()):
                        if not any(z):
                            continue
                        results["anchor"] += 1
                        hits = [(d,r) for d,r in options if lookup[d,r][z]==targets[d]]
                        for (i,r),(k,t) in combinations(hits,2):
                            if i==k:
                                continue
                            lifted = numerator(s,(j,i,k),(0,r,t),x,z,a)
                            if lifted is None:
                                digit = divide(x,s)
                                assert z == scale(a*s,turn(multiply(digit,digit)))
                                results["aligned"] += 1
                            else:
                                results["rotated"] += 1
    assert results == Counter(anchor=102436, aligned=348)
    print("Exhaustive bounded N=2, excluding zero arrays", dict(results))


def rotated():
    # Force all rotation cases by CRT, deliberately removing the digit cap.
    # This checks the identities and valuation only, not the small-height conclusion.
    s = 5
    checked = nonzero = 0
    for ds in permutations((2,4,6,8,10),3):
        bases = [d*s for d in ds]
        mods = [c*c+1 for c in bases]
        m = prod(mods)
        assert all(gcd(m//p,p)==1 for p in mods)
        for r,t in product(range(4), repeat=2):
            if r==t==0:
                continue
            turns = (0,r,t)
            for a,x in product((1,3), ((1,2),(-5,3),(7,-8))):
                z0 = 0
                for c,p,b in zip(bases,mods,turns,strict=True):
                    target = a*c*evaluate(x,c)**2
                    target = target*pow(s*pow(c,b,p),-1,p)-c
                    z0 += target*(m//p)*pow(m//p,-1,p)
                z = (z0%m,1)
                w,h = numerator(s,ds,turns,x,z,a)
                checked += 1
                nonzero += any(w)
    assert checked == nonzero == 5400
    print("Unbounded signed rotations, nonzero W", checked, nonzero)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    bounds()
    physical()
    bounded()
    rotated()
