"""Five common variable planes with independently chosen legal digits."""

from collections import Counter, defaultdict
from itertools import product
from math import gcd

from gfn_family_triples import N, LOW, evaluate, sub, turn, scale, multiply, divide


def bounds():
    # Supremum bounds hold even at the least admissible digit base.
    c = LOW
    assert 1449**2 > N and c > 2**158
    assert (1449+3*N*638)*c < 2**32*(c-1)
    assert 360*2**33 < 2**42
    assert 6*360*1276 < 2**22
    assert 1449*2**22 < 2**33
    assert N*638*2**22 < 2**53
    assert 638*2**42+2**53+1+2**33 < 2**54
    assert 2**54+(2**21-1)*2**33 < 2**55
    assert 3*2**(3*55-21) < c
    assert pow(3, N//4, 2*N) != 1 and pow(3, N//2, 2*N) == 1
    # Nine fractions give eight squarings. Check the bounds from the
    # valuation at 3 and from the quarter-bit height floor separately.
    power = 2**8
    assert 3**(power//4) > 2**54 and power//4 > 54
    print("Mean coefficient ceilings and norm exponent", 54, 33, (3*2**(3*55-21)).bit_length())
    print("Order of 3 modulo twice the digit count", N//2)


def residue(x, s):
    return x[0] % s, x[1] % s


def table(s, d, a):
    c = s*d
    p = c*c+1
    assert gcd(s,p) == 1
    images = defaultdict(list)
    for z in product(range(-c,c+1),repeat=2):
        images[s*evaluate(z,c) % p].append(z)
    choices = defaultdict(list)
    for xs in images.values():
        for x in xs:
            target = a*c*evaluate(x,c)**2 % p
            for z in images[target]:
                y = sub(scale(s,z),scale(a,turn(multiply(x,x))))
                q = divide(multiply((-c,-1),y),p)
                assert multiply((-c,1),q)==y
                choices[residue(x,s),residue(z,s)].append((x,z,q))
    return choices


def check(s, ds, a):
    j,i,k = ds
    tables = [table(s,d,a) for d in ds]
    stats = Counter()
    for key in tables[0].keys() & tables[1].keys() & tables[2].keys():
        for anchor,left,right in product(*(t[key] for t in tables)):
            x,z,q = anchor
            if not evaluate(x,j*s):
                continue
            def parts(d, peer):
                xp,zp,qp = peer
                u = divide(sub(xp,x),s)
                f = divide(sub(zp,z),s)
                p = divide(sub(qp,q),s)
                lhs = sub(scale(d-j,q),scale(2*a,turn(multiply(u,x))))
                corr = sub(scale(d,p),sub(scale(a,turn(multiply(u,u))),f))
                assert lhs == sub(turn(p),scale(s,corr))
                return u,p,corr
            u,p,b = parts(i,left)
            v,r,e = parts(k,right)
            h = scale(2*a,turn(sub(scale(i-j,v),scale(k-j,u))))
            const = turn(sub(scale(k-j,p),scale(i-j,r)))
            linear = sub(scale(i-j,e),scale(k-j,b))
            assert multiply(h,x) == sub(const,scale(-s,linear))
            w = sub(scale(j,const),scale(-1,turn(linear)))
            assert evaluate(sub(w,scale(j,multiply(h,x))),s*j)==0
            if not any(h):
                stats["affine"] += 1
                assert not any(sub(scale(i-j,v),scale(k-j,u)))
                if any(u):
                    stats["affine distinct inputs"] += 1
            else:
                stats["non-affine"] += 1
                if evaluate(h,j*s)==0:
                    stats["denominator vanishes at small size"] += 1
                if u != v and any(u) and any(v):
                    stats["three different inputs"] += 1
    return stats


def exception():
    """Affine inputs with non-affine outputs at the actual digit cap."""
    from gfn_family_power import CORE as s, LINE
    from gfn_discovery_parity_grid import HIGH

    d = 466
    c = d*s
    denominator = 958922753*976224257
    other, rem = divmod(s,denominator)
    assert not rem and gcd(denominator,other) == 1
    k = 146833307264495851
    assert k == 2*pow(other,-1,denominator) % denominator
    assert gcd(k,denominator) == 1 and 2**59 < denominator < 2**60
    r = other*k-1
    assert 0 < 2*r < s and (r*r-1) % s == 0
    peers = (466,472,478)
    assert LINE[:3] == peers
    for m in peers:
        assert LOW < m*s < HIGH
        # Positions J, 1, J^-1 of the output. Multiply the residual by J
        # to check the carry relation via an ordinary integer polynomial.
        z = ((r*r-1)//s, 2*d*(r+1), s*(m-d)**2)
        assert max(map(abs,z)) <= c
        j = m*s
        assert s*(z[0]*j*j+z[1]*j+z[2]) == (r*j+c)**2
    assert (peers[1]-d)**2*(peers[2]-d) != (peers[2]-d)**2*(peers[1]-d)
    # Two small linear forms for the same OUTPUT. Verify the certificates
    # by exact division. Each W is J^2 times a degree-one polynomial.
    certificates = (
        (-7198995692897308446159082915, 1298212291864770650743821019, 1851107378042256),
        (-177532490203007198702407691, 3904491717947118031793232584, 11514967680675950),
    )
    for u,v,q in certificates:
        w1,w0 = divide((k*k*u-q,k*k*v+q*c),denominator**2)
        assert denominator**2*(w1*c+w0) == k*k*(u*c+v)
        assert max(abs(u)+abs(v),abs(w1)+abs(w0)) < 2**93
    u1,_,q1 = certificates[0]
    u2,_,q2 = certificates[1]
    assert q1*u2 != q2*u1
    print("Affine input exception, distinct output certificates", len(certificates))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable shared-plane checks")
    bounds()
    exception()
    expected = {1: (1053232,1024936,8052,2532,2424), 3: (980204,958040,7704,1612,1540)}
    keys = ("non-affine","three different inputs","denominator vanishes at small size",
            "affine","affine distinct inputs")
    for a in (1,3):
        stats = check(5, (2,4,8), a)
        print("Multiplier", a, dict(stats))
        assert stats == Counter(dict(zip(keys,expected[a],strict=True)))
