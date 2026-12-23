"""Short prime-panel lift by one lattice row and a bounded quadratic filter."""

from collections import Counter
from itertools import product
from math import gcd, isqrt


def nearest(num, den):
    k = (2*abs(num)+den-1)//(2*den)
    return k if num >= 0 else -k


def norm(u):
    return u[0]*u[0]+u[1]*u[1]


def det(u, v):
    return u[0]*v[1]-u[1]*v[0]


def reduce_basis(u, v):
    while True:
        if norm(v) < norm(u):
            u, v = v, u
        k = nearest(u[0]*v[0]+u[1]*v[1], norm(u))
        if not k:
            break
        v = (v[0]-k*u[0], v[1]-k*u[1])
    if u[0] < 0:
        u = (-u[0], -u[1])
    if det(u, v) < 0:
        v = (-v[0], -v[1])
    return u, v


def row_basis(a, C, L, U):
    """Reduce the scaled lattice once for every translate with this slope."""
    assert C > 4*L*U and C & (C-1) == 0
    u, v = reduce_basis((U, a*L), (0, C*L))
    area = det(u, v)
    assert area == C*L*U and area*area > 2*(L*U)**2*norm(u)
    assert C % gcd(u[0]//U, u[1]//L) == 0
    return u, v, area


def clip_row(b, L, U, basis):
    """Clip the nearest row of a translated lattice to the original box."""
    u, v, area = basis
    center = U*(L+1), L*(U+1-2*b)
    row = nearest(det(u, center), 2*area)
    x, y = row*(v[0]//U), b+row*(v[1]//L)
    dx, dy = u[0]//U, u[1]//L
    intervals = []
    for base, step, limit in ((x, dx, L), (y, dy, U)):
        if step > 0:
            intervals.append((-((base-1)//step), (limit-base)//step))
        elif step < 0:
            intervals.append((-((limit-base)//(-step)), (base-1)//(-step)))
        elif not 1 <= base <= limit:
            return None
    low = max(a for a, b in intervals)
    high = min(b for a, b in intervals)
    if high < low:
        return None
    return x+low*dx, y+low*dy, dx, dy, high-low+1


def segment(a, b, C, L, U):
    """All 1..L by 1..U solutions of y = a x + b (mod C)."""
    return clip_row(b, L, U, row_basis(a, C, L, U))


def simple_root(a, b, c, r, q, steps):
    precision = 1
    while precision < steps:
        precision = min(2*precision, steps)
        modulus = q**precision
        r = (r-(a*r*r+b*r+c)*pow(2*a*r+b, -1, modulus)) % modulus
    return r


def short_roots(a, b, c, q, m, length):
    """Roots in 0..length-1 modulo q^(2m), with at least one q-unit coefficient."""
    assert q % 4 == 3 and length <= q**m
    modulus = q**(2*m)
    if a % q == 0:
        if b % q == 0:
            assert c % q
            return []
        r = -c*pow(b, -1, q) % q
        x = simple_root(a, b, c, r, q, 2*m)
        return [x] if x < length else []
    disc = (b*b-4*a*c) % modulus
    if disc == 0:
        x = (-b*pow(2*a, -1, q**m)) % (q**m)
        return [x] if x < length else []
    s = 0
    while disc % (q*q) == 0:
        disc //= q*q
        s += 1
    if disc % q == 0:
        return []
    r = pow(disc, (q+1)//4, q)
    if (r*r-disc) % q:
        return []
    r = simple_root(1, 0, -disc, r, q, 2*m-2*s)*q**s
    period = q**(2*m-s)
    reciprocal = pow(2*a, -1, period)
    solutions = [((z-b)*reciprocal) % period for z in (-r, r)]
    return sorted(x for x in solutions if x < length)


def filtered(d, J, C, L, U, q, m, stats):
    assert J % C == 0 and J % q and q**m > L
    inv = pow(d, -1, J*C)
    e = inv % J
    line = segment(-e*e % C, inv//J, C, L, U)
    hits = [(x, pow(d+J*x, -1, J*C)//J) for x in range(1, L+1)]
    hits = [(x, y) for x, y in hits if 1 <= y <= U]
    stats["residues"] += 1
    if line is None:
        assert not hits
        return []
    x, y, dx, dy, length = line
    assert hits == [(x+dx*i, y+dy*i) for i in range(length)]
    stats["multi"] += length > 1
    stats["rows"] += 1
    stats["short"] += length
    A, B = d+J*x, e+J*y
    roots = short_roots(J*J*dx*dy, J*(A*dy+B*dx), A*B-1, q, m, length)
    literal = [i for i in range(length) if ((A+J*dx*i)*(B+J*dy*i)-1) % (q**(2*m)) == 0]
    assert literal == roots
    stats["kept"] += len(roots)
    stats["two"] += len(roots) == 2
    return [(A+J*dx*i, B+J*dy*i) for i in roots]


def board(t):
    C = 1 << t
    J, q, m = 55*C, 7, 1
    H = J*C*q**2
    assert H % 3 == 1
    stats = Counter()
    selected = []
    for d in range(1, J, 2):
        if gcd(d, J) != 1:
            continue
        if 1 < d and d % q:
            b = pow(d, -1, H)
            k = (d*b-1)//H
            if d < b and k in (1, 4, 7, 10):
                selected.append((k, d, b))
        for a, b in filtered(d, J, C, 3, 10, q, m, stats):
            k, rem = divmod(a*b-1, H)
            assert not rem
            if a < b and k in (1, 4, 7, 10):
                selected.append((k, a, b))
                stats["central"] += 1
    direct = []
    for k in (1, 4, 7, 10):
        n = 1+H*k
        pairs = [(k, d, n//d) for d in range(3, isqrt(n)+1, 2) if n % d == 0]
        direct.extend(pairs)
        assert (1+sum(gcd(a, b) == 1 for _, a, b in pairs)) % 2 == int(not pairs)
    assert sorted(selected) == sorted(direct)
    print("Shift, proper pairs, locator", t, len(direct), stats)


def controls():
    tested = 0
    for slope, intercept in product((0, 1, -1, 7, 13, 16, 27, 77), range(31)):
        C, L, U = 1024, 8, 30
        line = segment(slope % C, intercept, C, L, U)
        literal = [(x, (slope*x+intercept) % C) for x in range(1, L+1)]
        found = []
        if line:
            x, y, dx, dy, n = line
            found = [(x+i*dx, y+i*dy) for i in range(n)]
        assert found == [(x, y) for x, y in literal if 1 <= y <= U]
        tested += 1
    assert all((y-x) % 4 == 0 for x, y in ((1, 1), (1, 5), (2, 2)))
    stats = Counter()
    C = 4096
    for q in (19, 23, 31, 43, 47):
        filtered(1+5*C, C*C, C, 15, 25, q, 1, stats)
    assert stats["short"] == 75
    print("General rows, long-segment tests", tested, stats)
    for q in range(19, 500, 4):
        if all(q % p for p in range(3, isqrt(q)+1, 2)):
            filtered(1+5*C, C*C, C, 15, 25, q, 1, stats)
    print("Extended long-segment controls", stats)
    C = 1 << 26
    positive = filtered(1+11*C, C*C, C, 6, 121, 7, 1, stats)
    digits = [(a//(C*C), b//(C*C)) for a, b in positive]
    assert digits == [(3, 117), (4, 116)]
    print("Two filtered hits", digits)
    kept = Counter()
    for a, b, c in product(range(49), repeat=3):
        if a % 7 == b % 7 == c % 7 == 0:
            kept["nonprimitive"] += 1
            continue
        got = short_roots(a, b, c, 7, 1, 7)
        assert got == [x for x in range(7) if (a*x*x+b*x+c) % 49 == 0]
        kept[len(got)] += 1
    print("All triples modulo 49", kept)
    larger = 0
    for q, m in ((7, 2), (11, 2), (7, 3)):
        modulus, length = q**(2*m), q**m
        for power, root, scale in product(range(2*m+1), (0, 2, length-1), (1, 3, 4)):
            a, b, c = 1, -2*root, root*root-scale*q**power
            got = short_roots(a, b, c, q, m, length)
            assert got == [x for x in range(length) if (a*x*x+b*x+c) % modulus == 0]
            larger += 1
    assert [x for x in range(15) if x*x % 49 == 0] == [0, 7, 14]
    print("Higher precisions", larger)


def bands():
    C, limit, ratio = 8192, 256, 4
    tested = 0
    for a, b in product((1, 7, 23, -1, -7, -23), range(0, 300, 5)):
        expected = []
        for x in range(1, 17):
            y = (a*x+b) % C
            if y > 0 and x*y < limit:
                expected.append((x, y))
        got = []
        for start in (1, 4, 16):
            width = min(17, start*ratio)-start
            line = segment(a % C, (b+a*(start-1)) % C, C, width, limit//start)
            if line:
                x, y, dx, dy, n = line
                for i in range(n):
                    pair = (x+start-1+dx*i, y+dy*i)
                    if pair[0]*pair[1] < limit:
                        got.append(pair)
        assert got == expected
        tested += 1
    print("Band controls", tested)


def physical():
    top = 1 << 26
    qs = []
    for q in range(top-1, top-(top >> 10), -4):
        if all(q % p for p in range(3, isqrt(q)+1, 2)):
            qs.append(q)
            if len(qs) == 4:
                break
    assert len(qs) == 4 and min(qs) > 37515002+21218
    assert min(qs)**100 > 2**2599
    print("Reserved primes", qs)
    for h, t, b, extras in ((166096403, 56000000, 1, 0),
                             (166096403, 52000000, 1, 3),
                             (166096403, 43000000, 1, 0),
                             (160096403, 49000000, 231000, 0)):
        bits = 166096404-h+12
        assert 2*bits+332192808-2*(166096404-h) == 332192832
        assert t > 2+3*bits and 2*t <= 112000000
        assert (2599*b)//100 > bits
        upper_j = 112000000-t+96987712
        assert upper_j < h-48
        starts = 332192808-26-(h+1)-t-(2*b+extras)*26-3-1
        print("J exponent, t, L exponent, J0 upper, start exponent", h, t, bits, upper_j, starts)
    for h, t, b, span in ((137096403, 87000050, 1116000, 29000014),
                          (127096403, 78375050, 1501000, 375000)):
        bits = 166096404-h+12
        count = bits//span+1
        assert (count-1)*span <= bits < count*span
        assert t > 2+2*bits+span and 2599*b//100 > bits
        assert t+48402919 < h-48
        starts = 332192808-26-(h+1)-t-(96987712-48402918)-52*b-3-1
        assert starts > 80000 and 6*t > 332192836
        ops = 2*332192835-2*t
        print("Narrow J, t, b, bands, starts, proof steps, seconds left",
              h, t, b, count, starts, ops, round(31557600-75*86400-4*ops*.0066899224, 4))


if __name__ == "__main__":
    controls()
    for t in (7, 8, 9):
        board(t)
    bands()
    physical()
