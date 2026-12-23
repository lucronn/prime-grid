"""A synchronized odd-power invariant for prime cores on the signed sphere."""
from collections import Counter
from math import gcd, isqrt, lcm, prod
from time import process_time

from flint import arb, ctx, fmpz

FERMAT = (5, 17, 257, 65537)
PRODUCT = prod(FERMAT)
BINARY = 1 << 18
CELL = 27 << 28
MODULUS = CELL*PRODUCT
J = 201_326_595


def exponents():
    table = {}
    r = 5
    for a in range(1, 65536, 2):
        assert r % 8 == 5 and r not in table
        table[r] = pow(a, -1, 65536)
        r = r*25 % BINARY
    assert len(table) == BINARY//8 and r == 5
    return table


INVERSE = exponents()


def signature(z):
    return pow(z, INVERSE[z % BINARY], PRODUCT)


def contribution(x, y):
    g = gcd(x, y)
    return signature((x//g)**2 + (y//g)**2)


def predicted(n):
    factors = fmpz(n).factor()
    if prod(a+1 for _,a in factors) % 4 != 2:
        return 0, None
    p, = (int(q) for q,a in factors if a % 2)
    assert p % 24 == 5
    s = isqrt(n//p)
    assert p*s*s == n
    return signature(p), (p,s)


def walk(depth, t=1, x=1, y=-2):
    if depth == 0:
        yield t,x,y
        return
    for a,b,c in ((-t,x,y),(t,-x,y),(t,x,-y)):
        offset = 2*(a+b+c)
        yield from walk(depth-1, 3*a-offset, 3*b-offset, 3*c-offset)


def test_spheres():
    points = labels = marks = repeated = 0
    observed = set()
    for e in range(1,24,2):
        total = 2*3**e
        signatures = Counter()
        for t,x,y in walk(e//2):
            assert 1 == t%3 == x%3 == y%3
            assert t*t+x*x+y*y == total and x%2 and not y%2
            signatures[abs(t)] ^= contribution(x,y)
            points += 1
        for u in range(1,isqrt(total)+1,2):
            if u%3 == 0:
                continue
            labels += 1
            tag, mark = predicted(total-u*u)
            assert signatures[u] == tag
            if mark:
                p,s = mark
                marks += 1
                repeated += s % p == 0
                if gcd(PRODUCT,p) == 1:
                    observed.add(tag)
                    for q in FERMAT:
                        assert pow(tag,(q-1)//2,q) == pow(p,(q-1)//2,q)
    print("Sphere incidences, labels, marks, repeated core, distinct unit tags",
          points, labels, marks, repeated, len(observed))
    for n in (5**3,5**5,5**7,5**9,29**3,29**5,29**3*13**2,5**3*7**2):
        value = 0
        for x in range(1,isqrt(n)+1,2):
            y = isqrt(n-x*x)
            if y*y+x*x == n:
                value ^= contribution(x,y)
        assert value == predicted(n)[0]


def orbit_check():
    """Exhaust all components under odd powering, including odd prime powers."""
    for parts in (((7,1),(13,1)), ((7,1),(13,2)), ((5,2),(17,1))):
        modulus = prod(p**k for p,k in parts)
        orders = [p-1 for p,k in parts]
        twos = [a & -a for a in orders]
        binary = 4*max(twos)
        group_order = lcm(*(p**(k-1)*(p-1) for p,k in parts))
        odd = group_order//max(twos)
        size = binary*modulus
        representatives = set()
        for z in range(5,size,8):
            if gcd(z,modulus) != 1:
                continue
            power = odd*INVERSE[pow(z,odd,BINARY)]
            normalized = pow(z,power,size)
            assert normalized % binary == 5
            representatives.add(normalized)
            for k in (3,5,7,11):
                w = pow(z,k,size)
                j = odd*INVERSE[pow(w,odd,BINARY)]
                assert pow(w,j,size) == normalized
        assert len(representatives) == prod(twos)
        print("Odd modulus, binary modulus, distinct tags", modulus,binary,len(representatives))


def crt(residues):
    result = 0
    size = 1
    for m,value in residues:
        result += size*((value-result)*pow(size,-1,m)%m)
        size *= m
    return result


def phase():
    """At the huge target compute the residue 2*3^E in each component."""
    binary = 1 << 28
    target = [(binary,2*pow(3,pow(3,J,1<<26),binary)), (27,0)]
    target.extend((q,2*pow(3,pow(3,J,q-1),q)) for q in FERMAT)
    total = crt(target)
    roots = [1,3,5,7]
    for j in range(4,29):
        roots = [a for r in roots for a in (r,r+(1<<(j-1)))
                 if (a*a+101-total) % (1<<j) == 0]
        assert len(roots) == 4
    rest = PRODUCT//5
    x = crt([(binary,min(roots)),(27,13),(5,2),(rest,1)])
    y = crt([(CELL,10),(PRODUCT,0)])
    t = crt([(CELL,1),(5,0)] +
            [(q,int(fmpz((total-1)%q).sqrtmod(q))) for q in FERMAT[1:]])
    assert (t*t+x*x+y*y-total) % MODULUS == 0 and gcd(x,MODULUS) == 1
    print("M, T mod M, t, x, y", MODULUS, total, t, x, y)
    return t,x,y


def same_residues(x, y):
    for multiplier in (1,7):
        inv = pow(multiplier,-1,MODULUS)
        b = y*inv % MODULUS
        for k in range(10000):
            a = x*inv % MODULUS + k*MODULUS
            p = a*a + b*b
            if fmpz(p).is_prime():
                break
        else:
            raise ValueError("No prime lift")
        u,v = multiplier*a,multiplier*b
        assert u % MODULUS == x and v % MODULUS == y
        assert gcd(u,v) == multiplier and p%24 == 5
        assert contribution(u,v) == signature(p)
        assert (signature(p) % 65537 == 1) == (multiplier == 1)
        print("g, x, y, p, normalized core mod 65537",
              multiplier,u,v,p,signature(p)%65537)


def split_matrix(x, y):
    """Explicit incidence family with the same target residue at every position."""
    width = 3**48
    lower = width//21
    selected = []
    first = lower + (x*pow(7,-1,MODULUS)-lower)%MODULUS
    for a in range(first,width//7,MODULUS):
        if fmpz(a).is_prime():
            selected.append(a)
    rows = []
    for p in selected:
        a = crt([(MODULUS//27, (y-10)*pow(width,-1,MODULUS//27)),
                 (7, -9*pow(width,-1,7)),
                 (p,-10*pow(width,-1,p))])
        v = 10+a*width
        assert v%MODULUS == y and v%p == 0 and v%7 == 1 and v < lower**3
        row = 0
        for j,u in enumerate(selected):
            yes = contribution(7*u,v) % 65537 != 1
            assert yes == (v%u == 0)
            row |= int(yes)<<j
        rows.append(row)
    assert selected and max(r.bit_count() for r in rows) <= 2
    basis = {}
    for row in rows:
        while row:
            pos = row.bit_length()-1
            if pos not in basis:
                basis[pos] = row
                break
            row ^= basis[pos]
    assert 2*len(basis) >= len(rows)
    print("Explicit matrix size and binary rank", len(rows), len(basis))


def rank_floor():
    x = arb(3)**128
    count = x/x.log() - arb("1.25506")*(x/3)/(x/3).log()
    count -= 4*x/(65536*(x/65537).log())
    assert count > x/(2*x.log())
    assert x/(4*MODULUS*x.log()) > 2**128
    assert MODULUS < 3**41 and MODULUS//27 < 3**38
    assert 169+41+38+128 == 376 < 3*127
    print("Worst-case rank exceeds 2^128")


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions")
    start = process_time()
    ctx.prec = 128
    ctx.threads = 1
    assert PRODUCT == (2**32-1)//3 and prod(q-1 for q in FERMAT) == 2**30
    test_spheres()
    orbit_check()
    _,x,y = phase()
    same_residues(x,y)
    split_matrix(x,y)
    rank_floor()
    print("CPU seconds", process_time()-start)
