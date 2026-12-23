"""Count a complete progression of norms through a single triangular gate."""

from cmath import exp, pi
from collections import Counter, defaultdict
from decimal import Decimal as D
from math import gcd, isqrt, log, sqrt


def product(x, y, u, v):
    return x*u-2*y*v, x*v+y*u


def rotations(k, h):
    ramified = 1 if k % 2 else 2
    p = (k*k+2)//ramified
    assert all(p % d for d in range(2, isqrt(p)+1))
    scale = ramified*p**(2*h-1)
    u, v = k, 1
    positive = []
    for j in range(h):
        factor = p**(h-1-j)
        assert u > 0 and v > 0
        assert (u*u+2*v*v)*factor**2 == scale
        positive.append((u*factor, v*factor))
        u, v = product(u, v, k*k-2, 2*k)
        assert u % ramified == v % ramified == 0
        u, v = u//ramified, v//ramified
    u, v = positive[-1]
    assert k*u < 2*v
    return p, scale, [(x, -y) for x, y in reversed(positive)]+positive


def seam(a, c, k, p, edge):
    u, v = edge
    residue = a-k*c if k % 2 else (k//2)*a+c
    return residue % p != 0 and u*a <= 2*v*c


def direct(n):
    points = []
    for y in range(1, isqrt(n//2)+1):
        x = isqrt(n-2*y*y)
        if x and x*x+2*y*y == n:
            points.append((x, y))
    return points


def triangle(limit):
    """Tabulate the scaled congruence by one axis on miniature inputs."""
    k = 3
    p, scale, normals = rotations(k, 2)
    xmax = isqrt(scale*limit)
    squares = defaultdict(list)
    for a in range(1, xmax+1):
        squares[a*a % scale].append(a)
    records = []
    for c in range(1, (xmax-1)//k+1):
        for a in squares[-2*c*c % scale]:
            if a > k*c:
                n = (a*a+2*c*c)//scale
                records.append((a*a, n, seam(a, c, k, p, normals[-1])))
    return scale, records


def miniatures():
    # Distinct starts modulo 11 give disjoint progressions, including descendants.
    stride = 72*11
    scale, records = triangle(17+72*10+22*stride)
    stats = Counter()
    for starts in (range(4), range(7, 11)):
        counts = Counter()
        for start in starts:
            first = 17+72*start
            if first % 11 == 0:
                continue
            values = [len(direct(first+i*stride)) for i in range(8)]
            for d in (2, 3, 4, 6, 8, 12):
                for u in range(min(8, d)):
                    size = len(values[u::d])
                    base = first+u*stride
                    step = stride*d
                    last = base+(size-1)*step
                    assert base < step and size <= 4
                    gates = [cut for a2, n, cut in records
                             if a2 <= scale*last and (n-base) % step == 0]
                    expected = sum(values[u::d])
                    assert gates.count(False) == expected
                    counts["queries"] += 1
                    counts["counts"] += expected
                    counts["seam errors"] += (len(gates)-expected) % 2
            for size in range(5, 24):
                last = first+(size-1)*stride
                leaked = sum(not cut and a2 <= scale*last and n > last
                             and (n-first) % stride == 0 for a2, n, cut in records)
                counts["radial errors"] += leaked % 2
        print("starts", starts, dict(counts))
        stats.update(counts)
    assert stats["seam errors"] and stats["radial errors"]
    # One original class, counting each lattice point even without divisibility by S.
    base, step = 17, 2*stride
    for size in range(1, 5):
        last = base+(size-1)*step
        p, _, normals = rotations(3, 2)
        roots = defaultdict(list)
        limit = isqrt(scale*last)
        for a in range(1, limit+1):
            roots[a*a % step].append(a)
        wrong = sum(a > 3*c and not seam(a, c, 3, p, normals[-1])
                    for c in range(1, (limit-1)//3+1)
                    for a in roots[(scale*base-2*c*c) % step])
        correct = sum(len(direct(base+i*step)) for i in range(size))
        if (wrong-correct) % 2:
            print("unscaled modulus", size, wrong, correct)
            return
    raise AssertionError("need a failed modulus control")


def large_rotations():
    p, scale, normals = rotations(66, 37)
    assert p == 2179
    stats = Counter()
    sectors = set()
    # Plant (3,164) at the vertical seam and points near both axes.
    for t in (*range(320), 747, 4400, 5050):
        n = 17+72*t
        if n % p == 0:
            continue
        for x, y in direct(n):
            accepted = []
            for sign in (1, -1):
                for j, (u, v) in enumerate(normals):
                    a, c = product(x, sign*y, u, -v)
                    if 0 < 66*c < a:
                        assert a*a+2*c*c == scale*n
                        assert (j == 73) == ((33*a+c) % p != 0)
                        assert not seam(a, c, 66, p, normals[-1])
                        sectors.add(j)
                        accepted.append((a, c))
                    stats["signed rotations"] += 1
                    a, c = product(-x, sign*y, u, -v)
                    if 0 < 66*c < a:
                        assert seam(a, c, 66, p, normals[-1])
                        stats["rejected"] += 1
                    stats["signed rotations"] += 1
            assert len(accepted) == 1
            stats["points"] += 1
    assert stats["rejected"]
    print("rotation checks", dict(stats), "sectors", len(sectors), "scale bits", scale.bit_length())
    # The reduced ranges need not cover every angle. Plant a point in each open cell.
    for j, (u, v) in enumerate(normals):
        x, y = product(u, v, 528, 1)
        x = 6*(x >> 398)+3
        y = (1 if y >= 0 else -1)*(18*(abs(y)//3 >> 398)+2)
        while (x*x+2*y*y) % p == 0:
            x += 6
        assert x > 0 and (x*x+2*y*y) % 72 == 17
        a, c = product(x, y, u, -v)
        assert 0 < 66*c < a and not seam(a, c, 66, p, normals[-1])
        assert (j == 73) == ((33*a+c) % p != 0)
    print("deliberately planted sectors", len(normals))


def filter_checks():
    transforms = intervals = dyadic = 0
    signs = set()
    for q in (5, 7, 11, 13, 17, 19, 23):
        units = {x*x % q for x in range(1, q)}
        sign = 1 if (-2 % q) in units else -1
        signs.add(sign)
        roots = [exp(2j*pi*x/q) for x in range(q)]
        for n in range(1, q):
            simple = [c for c in range(q) if (n-2*c*c) % q in units]
            zeros = [c for c in range(q) if (n-2*c*c) % q == 0]
            assert 2*len(simple) == q-sign-len(zeros)
            for h in range(1, q):
                total = sum(roots[h*c % q] for c in simple)
                correction = sum(roots[h*c % q] for c in zeros)
                kl = sum(roots[(-n*u-h*h*pow(8*u, -1, q)) % q] for u in range(1, q))
                assert abs(2*total+correction-sign*kl) < 1e-10
                assert abs(total) <= sqrt(q)+1
                transforms += 1
    assert signs == {-1, 1}
    for q in (35, 77, 143):
        roots = [exp(2j*pi*x/q) for x in range(q)]
        units = {x*x % q for x in range(1, q) if gcd(x, q) == 1}
        for offset in (1, 9):
            hits = [int((1-2*(offset+24*2179*t)**2) % q in units) for t in range(q)]
            spectrum = [sum(hits[t]*roots[h*t % q] for t in range(q)) for h in range(q)]
            for length in (1, q//3, q-1, q, 2*q+7):
                actual = sum(hits[t % q] for t in range(length))
                expected = length*sum(hits)/q
                completed = sum(spectrum[h]*sum(roots[-h*t % q] for t in range(length))
                                for h in range(q))/q
                assert abs(completed-actual) < 1e-9
                assert abs(actual-expected) <= (1+log(q))*9*sqrt(q)
                intervals += 1
    scale = 2*2179**73
    for exponent in range(5, 13):
        modulus = 1 << exponent
        squares = {x*x % modulus for x in range(modulus)}
        for c in range(1, modulus, 8):
            assert (scale-2*c*c) % modulus in squares
            dyadic += 1
    print("local transforms, completed intervals, dyadic checks", transforms, intervals, dyadic)


def calendar():
    h, m = 325221, 163
    assert (h+m-1)//m <= 66**2//2
    assert m*2**11 < 2**19
    # All local CRT classes use at most this modulus before the odd slope.
    size = 110730965+5+48402918+19+877
    assert 166096404+402-size-8-1 > 6000000
    assert 2**804 < 2*2179**73 < 2**877 and 24*2179 < 2**16
    omega = 2063687+173058924//25
    qbits = 48402918+173058924
    assert omega+4 < 2**24 and qbits+1 < 2**28
    main = 166096404+402-8-16-1-omega-68
    error = 28+2*omega+qbits//2
    assert error < main-1 and main-1 >= 157110669
    print("omega, main lower, error upper, remaining lower", omega, main, error, main-1)
    slots, replies = 16*h, 16*m+11
    room = D("19919554.706349")-18-replies-D(2*slots)/10**6
    room -= D(slots+replies)/(320*10**9)
    print("columns exponent", 166096404+402-size-8-1)
    print("slots, replies, room, all-in s/reply", slots, replies,
          f"{room:.6f}", f"{room/replies:.9f}")


if __name__ == "__main__":
    miniatures()
    large_rotations()
    filter_checks()
    calendar()
