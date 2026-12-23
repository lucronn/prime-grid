"""Check fixed rotations and variable-height reduction on small integer norms."""

from collections import Counter
from functools import cache
from math import gcd, isqrt, prod

from overlap_check import factor
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonpatch import angular_floor, conic_points
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryrough import ordinary
from structure import primes_through
from theta_decode import Field, moments


PRIMES = primes_through(1500)
LABELS = range(7, 1544, 24)


def norm(x, y):
    return x*x+6*y*y


def multiply(z, w):
    a, b = z
    c, d = w
    return a*c-6*b*d, a*d+b*c


def fold(z):
    return tuple(map(abs, z))


def signed(points):
    for x, y in points:
        yield x, y
        yield x, -y


def count_rotations(s):
    return prod(2*e+1 for p, e in factor(s, PRIMES) if p % 24 in (1, 5, 7, 11))


def fixed():
    stats = Counter()
    scales = [s for s in range(1, 36) if gcd(s, 6) == 1]+[49, 55, 77, 175]
    for s in scales:
        sf = dict(factor(s, PRIMES))
        rotations = [(s, 0), *signed(conic_points(s*s))]
        assert len(rotations) == count_rotations(s)
        for n in LABELS:
            nf = dict(factor(n, PRIMES))
            points = list(conic_points(n))
            target = set(conic_points(n*s*s))
            predicted = Counter(fold(multiply(point, w)) for point in points for w in rotations)
            assert set(predicted) == target
            assert len(target) % 2 == ordinary(n*s*s)
            odd = [p for p, e in nf.items() if e % 2]
            flip = len(odd) == 1 and sf.get(odd[0], 0) % 2
            assert ordinary(n*s*s) ^ ordinary(n) == flip
            if gcd(s, n) == 1:
                assert sum(predicted.values()) == len(target)
            if nf == {n: 1}:
                e = sf.get(n, 0)
                assert len(target)*(2*e+1) == (e+1)*len(rotations)
                stats["prime cases"] += 1
            near = sum(angular_floor(n*s*s, x, y, 4) == 0 for x, y in target)
            stats["near parity changes"] += near % 2 != ordinary(n*s*s)
            stats["labels"] += 1
            stats["scaled points"] += len(target)
            stats["collisions"] += sum(predicted.values())-len(target)
            stats["changed bits"] += flip
    print("Fixed scales", dict(stats))
    best = (0, 1)
    price = {}
    for s in range(1, 10001):
        if gcd(s, 6) != 1:
            continue
        count = count_rotations(s)
        if count*count*best[1] > best[0]**2*s:
            best = count, s
        for degree in (1, 2, 3, 32):
            def precision(bits):
                return (bits*(degree+1)+2*degree)//(2*degree+1)
            added = precision(166490646+(s-1).bit_length())-precision(166490646)
            price[degree] = max(price.get(degree, (0, 0)), (count/2**added, -s))
    assert best == (9, 35)
    print("Angular optimum", best, "rounded gains and negative scales", price)


@cache
def primitive(m):
    # A primitive direction modulo simultaneous negation. Include the vertical axis.
    points = [(c, d) for c, d in signed(conic_points(m)) if gcd(c, d) == 1]
    if m == 1:
        points.append((1, 0))
    if m == 6:
        points.append((0, 1))
    return points


def rotated(z, c, d):
    return multiply(z, (c*c-6*d*d, -2*c*d))


def less(n, m, a, k, b):
    # Compare m*T-a and k*T-b, T=sqrt(n+1/8).
    delta = m-k
    diff = 8*(a-b)
    if delta == 0:
        return diff > 0
    if delta > 0:
        return diff > 0 and (64*n+8)*delta*delta < diff*diff
    return diff >= 0 or (64*n+8)*delta*delta > diff*diff


def from_source(n, z):
    best = None
    for m in range(1, isqrt(256*n)+2):
        for c, d in primitive(m):
            a, b = rotated(z, c, d)
            if best is None or less(n, m, a, best[0], best[1]):
                best = m, a, b, c, d
            else:
                assert less(n, best[0], best[1], m, a)
    m, a, b, c, d = best
    assert b and a == isqrt(m*m*n) and less(n, m, a, 0, -1)
    if b < 0:
        d = -d
    return m, a, abs(b), -c*pow(d, -1, m) % m


def reduced(n, m, a, b, h, z, c, d):
    # Choose j nearest (h-6b/F)/m. The radical has a negative coefficient.
    denom = 48*b*b+m*m
    radical = isqrt((64*n+8)*(12*b*m)**2)+1
    j = ((2*h+m)*denom-96*b*a-radical)//(2*m*denom)
    t = h-m*j
    e, f = (c*t-6*d)//m, (d*t+c)//m
    assert c*f-d*e == 1
    return less(n, m, a, norm(e, f), rotated(z, e, f)[0])


def lifts(n, m, a, b, stats, real_sign=1):
    answers = []
    raw = 0
    for c, d in primitive(m):
        x, y = rotated((a, b), c, -d)
        if x % (m*m) or y % (m*m):
            continue
        raw += 1
        z = x//(m*m), y//(m*m)
        assert norm(*z) == n and rotated(z, c, d) == (a, b)
        h = -c*pow(d, -1, m) % m
        assert (h*h+6) % m == 0
        if all(e == 1 for _, e in factor(n, PRIMES)):
            g = gcd(a, b)
            q = m//gcd(m, 6)
            assert h % q == (a//g)*pow(b//g, -1, q) % q
            assert h % gcd(m, 6) == 0
            stats["squarefree inversions"] += 1
        if reduced(n, m, a, b, h, z, c, d):
            if z[0]*real_sign < 0:
                stats["opposite real sign"] += 1
                continue
            answers.append(((m, a, b, h), fold(z)))
            stats["conjugate sources"] += z[1] < 0
    stats["raw"] += raw
    stats["duplicate lifts"] += max(0, raw-1)
    stats["after reduction"] += len(answers)
    return answers


def reverse(n, stats):
    truth = {from_source(n, z): z for z in conic_points(n)}
    assert len(truth) == len(set(conic_points(n)))
    found = {}
    for m in range(1, isqrt(256*n)+2):
        stats["heights"] += 1
        a = isqrt(m*m*n)
        rem = m*m*n-a*a
        b = isqrt(rem//6)
        if 6*b*b != rem or not less(n, m, a, 0, -1):
            continue
        stats["square windows"] += 1
        for key, source in lifts(n, m, a, b, stats):
            assert key not in found
            found[key] = source
    assert found == truth, (n, found, truth)
    stats["labels"] += 1
    assert len(found) % 2 == ordinary(n)
    return len(found) % 2


def variable():
    stats = Counter()
    for n in LABELS:
        reverse(n, stats)
    print("Variable heights", dict(stats))
    stats.clear()
    field = Field(28)
    for k in (0, 2, 6):
        for scale in (1, 25):
            labels = [scale*(96*(120+k-17*i)+79) for i in range(8)]
            answer = [i for i, n in enumerate(labels) if reverse(n, stats)]
            expected = [i for i, n in enumerate(labels) if ordinary(n)]
            assert moments(field, 2, answer, 4) == moments(field, 2, expected, 4)
            stats["field sums"] += 4
    print("Variable rows", dict(stats))
    for t, expected in ((167, 1), (175, 2)):
        n = 49*norm(t, 1)
        stats.clear()
        answers = lifts(n, 7, 49*t, 49, stats, real_sign=-1)
        assert len(answers) == expected and stats["raw"] == 2
        for key, z in answers:
            assert key == from_source(n, (-z[0], z[1]))
        print("Ambiguity", t, answers, dict(stats))


if __name__ == "__main__":
    fixed()
    variable()
