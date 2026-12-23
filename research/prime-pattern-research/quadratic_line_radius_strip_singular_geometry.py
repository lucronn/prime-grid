"""Integer checks of low lifts, shared-prefix collisions and real shell witnesses."""

from collections import Counter, defaultdict
from itertools import combinations
from math import gcd, isqrt


def combine(a, m, r, q):
    return a+m*((r-a)*pow(m, -1, q) % q)


def centers(b, n, P):
    H = 7*3**b
    B = 3*H*H
    X = 1
    while 3*X <= 8*n*B:
        X *= 3
    offset = B*(2*n-1)**2
    D = 3
    while D**3 <= offset+X:
        D *= 3
    assert B % D == 0
    c = combine(8, 16, 1, D)
    c = combine(c, 16*D, 2, 7)
    if P == 35:
        c = combine(c, 112*D, 1, 5)
    m = 16*D*P
    low = offset+X//2+1
    for A in range(low+(c-low) % m, offset+X, m):
        assert offset < A < B*(2*n+1)**2
        yield A, B, H, D


def residues(A, U):
    squares = defaultdict(list)
    for y in range(U):
        squares[y*y % U].append(y)
    for x in range(U):
        for y in squares[(A-x*x) % U]:
            yield x, y


def lifted(A, B, H, stats):
    radius = isqrt(A)
    count = 0
    for a, c in residues(A, H):
        count += 1
        target = (A-a*a-c*c)//H*pow(2, -1, H) % H
        g = gcd(c, H)
        step = H//g
        inverse = pow(c//g, -1, step)
        total = 0
        for i in range((1-a) % 2, (radius-a)//H+1, 2):
            right = target-a*i
            if right % g:
                continue
            j0 = right//g*inverse % step
            x = a+H*i
            for j in range(j0, (radius-c)//H+1, step):
                y = c+H*j
                if y % 4 != 2:
                    continue
                diff = A-x*x-y*y
                assert diff % (H*H) == 0
                stats["rectangle hits"] += 1
                if diff <= 0 or diff % B:
                    continue
                t = isqrt(diff//B)
                if t % 2 and B*t*t == diff:
                    total += 1
                    yield x, y, t
        stats["empty"] += total == 0
        stats["multiple"] += total > 1
    assert count == 32*H//21
    stats["seeds"] += count


def direct(A, B, n):
    for t in range(1, 2*n, 2):
        label = A-B*t*t
        for x in range(1, isqrt(label)+1, 2):
            y = isqrt(label-x*x)
            if x*x+y*y == label:
                assert y % 4 == 2
                yield x, y, t


def collisions(points, B, D, b, stats):
    for k in range(1, b+1):
        U = 3**k
        groups = defaultdict(list)
        for x, y, t in points:
            groups[x % U, y % U].append((x, y, t))
        for group in groups.values():
            for (x, y, t), (xx, yy, tt) in combinations(group, 2):
                dx, dy = (xx-x)//U, (yy-y)//U
                d = gcd(dx, dy)
                r, s = dx//d, dy//d
                assert 2*d*(x*r+y*s) == B//U*(t*t-tt*tt)-U*(dx*dx+dy*dy)
                stats["collisions"] += 1
                stats["cross label"] += t != tt
                if (x*r+y*s) % 3:
                    assert B//U % (3*gcd(d, B//U)) != 0
                    stats["short height exception"] += 1
                    continue
                assert (x*s-y*r) % 3
                roots = [j for j in range(D) if ((x-j*s)**2+(y+j*r)**2-1) % D == 0]
                assert len(roots) == 2
                stats["simple pairs"] += 1


def dot(a, b):
    return a[0]*b[0]+a[1]*b[1]


def det(a, b):
    return a[0]*b[1]-a[1]*b[0]


def add(a, m, b):
    return a[0]+m*b[0], a[1]+m*b[1]


def nearest(a, b):
    if b < 0:
        a, b = -a, -b
    return (2*a+b)//(2*b)


def reduce_lattice(x, y, U):
    if x % 3:
        e, f = (U, 0), (-y*pow(x, -1, U) % U, 1)
    else:
        e, f = (0, U), (1, -x*pow(y, -1, U) % U)
    while True:
        if dot(e, e) > dot(f, f):
            e, f = f, e
        if 2*abs(dot(e, f)) <= dot(e, e):
            assert abs(det(e, f)) == U
            return e, f
        f = add(f, -nearest(dot(e, f), dot(e, e)), e)


def near_shell(x, y, U, P, e, f, label):
    # First lift the norm modulo U², then fix parity and the seven class.
    rhs = (label-x*x-y*y)//U
    if x % 3:
        x += U*(rhs*pow(2*x, -1, U) % U)
    else:
        y += U*(rhs*pow(2*y, -1, U) % U)
    x = combine(x, U*U, 1, 7)
    y = combine(y, U*U, 1, 7)
    x = combine(x, U*U*P, 1 if label % 16 == 5 else 5, 8)
    y = combine(y, U*U*P, 2, 8)
    r = isqrt(label)
    target = (3*r//5, 4*r//5)
    delta = add(target, -1, (x, y))
    step = 8*P*U
    delta = add(delta, -step*nearest(det(e, delta), step*det(e, f)), f)
    delta = add(delta, -step*nearest(dot(e, delta), step*dot(e, e)), e)
    a, c = add(target, -1, delta)
    error = abs(a*a+c*c-label)
    assert error % (16*P*U*U) == 0
    assert a % 4 == 1 and c % 8 == 2
    if 4096*dot(e, e) >= U:
        assert min(a, c) > 0
        assert dot(delta, delta) <= 33**2*step*step*U
        bound = 34*step*isqrt(U)
        assert error <= bound*(2*r+2+bound)
    return error


def occupied(k):
    U = 3**k
    A, B, H, D = next(centers(3*k-4, 2, 7))
    assert D == U**2
    small = isqrt((U-1)//4096)
    short = [(r, s) for r in range(-small, small+1) for s in range(-small, small+1)
             if 0 < 4096*(r*r+s*s) < U]
    count = bad = maximum = 0
    for x, y in residues(A, U):
        count += 1
        e, f = reduce_lattice(x, y, U)
        rare = 4096*dot(e, e) < U
        assert rare == any((x*r+y*s) % U == 0 for r, s in short)
        bad += rare
        for t in (1, 3):
            error = near_shell(x, y, U, 7, e, f, A-B*t*t)
            if not rare:
                maximum = max(maximum, error)
    assert 3*count == 4*U and 4096*bad <= 27*U
    print("k, prefixes, short, max relative error", k, count, bad, maximum/(H*H))


if __name__ == "__main__":
    stats = Counter()
    for b, n in ((3, 4), (4, 4), (3, 8)):
        for A, B, H, D in centers(b, n, 35):
            points = list(direct(A, B, n))
            assert sorted(lifted(A, B, H, stats)) == sorted(points)
            collisions(points, B, D, b, stats)
            stats["centers"] += 1
            stats["labels"] += n
            stats["points"] += len(points)
    print("Complete rows", dict(stats))
    for k in (6, 8):
        occupied(k)
