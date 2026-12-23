"""Small exact controls on two coprime quaternion shells and the square sampler."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import product
from math import ceil, factorial, gcd, isqrt, log, log1p, prod
from time import process_time

from cycle_bit import SQUARE_SECONDS
from quadratic_gaussian import bilinear
from quadratic_single_bounds import B, LIVE, M, N
from quadratic_theta_block import theta
from structure import primes_through


def supply():
    c_bits = (N-M)//2-31
    beta_bits = N-M//2-24_228_000-56
    assert Q(3, 4)+Q(2, 2**30) < Q(7, 8)**2
    assert 64*(2*2_063_688)**63 < 2**1500
    assert c_bits-1500 > 27_000_000
    assert Q(6**64, factorial(64)) < Q(1, 2**100)
    density = Q(7, 11*256)-Q(2, 2**100)
    assert density*Q(4, 5) > Q(1, 512)
    assert 128 > 184*Q(694, 1000)
    assert c_bits+beta_bits-9 == 114_185_587
    mass = Q(2_043_083, 10**15)
    shift = mass*(1+Q(2, B))
    assert shift/(1-shift) < Q(2_043_084, 10**15)
    print("Raw c and beta bits, joint bits, mean shift cap",
          c_bits, beta_bits, c_bits+beta_bits-9, float(shift/(1-shift)))

    counts = Counter()
    for p in primes_through(61)[1:]:
        h = pow(2, M//2, p)
        first = [((h*c)**2-1) % p for c in range(p)]
        assert first.count(0) == 2
        if p == 3:
            assert first[0] != 0
        allowed = [(a, b) for a in first for b in range(p) if a or b]
        assert len(allowed) == p*p-2
        counts["local pairs"] += len(allowed)
        used = set()
        for j in range(1, p, 2):
            roots = {i for i, (a, b) in enumerate(allowed)
                     if (a*a-2*(b*j)**2) % p == 0}
            assert len(roots) == (2*(p-2) if p % 8 in (1, 7) else 0)
            assert used.isdisjoint(roots)
            used.update(roots)
            counts["labels"] += 1
        if p % 8 in (1, 7):
            chance = Q(2*(p-2), p*p-2)
            assert (1-chance)/(1-Q(2, p+1)) == 1+Q(2*p, (p-1)*(p*p-2))
            assert (1-2*chance)/(1-chance)**2 == 1-Q(2*(p-2), p*p-2*p+2)**2
            assert Q(2*(p-2), p*p-2*p+2)**2 < Q(4, p*p-1)
    print("Local controls", dict(counts))

    path = (2*N-2)*SQUARE_SECONDS+Q(2*N-M-1, 1000)
    reserve = 75*86400+Q(LIVE, 1000)
    select = 365*86400-reserve-2*path
    assert select*320*10**9*8 < 2**66
    rate = 30.8640344054*1.000013398/(2*N*log(2))
    for correction in (1, 1+float(shift/(1-shift))):
        p = rate*correction
        tests = ceil(log(.5)/log1p(-p))
        print("Modeled mean, trials, T4-years, selection days", p*LIVE, tests,
              float((reserve+(tests+1)*path)/(365*86400)), float(select/86400))


def norm(point):
    a, b, c, d = point
    return a*a+b*b+2*(c*c+d*d)


def star(point):
    a, b, c, d = point
    return a, -b, -c, -d


def multiply(left, right):
    a, b, c, d = left
    x, y, e, f = right
    return (a*x-b*y-2*(c*e+d*f), a*y+b*x-2*(d*e-c*f),
            a*e-b*f+c*x+d*y, a*f+b*e+d*x-c*y)


def two_squares(n):
    rows = defaultdict(list)
    for a in range(-isqrt(n), isqrt(n)+1):
        bound = isqrt(n-a*a)
        for b in range(-bound, bound+1):
            rows[a*a+b*b].append((a, b))
    return rows


def shell(n):
    rows = two_squares(n)
    return [first+second for j in range(n//2+1)
            for first in rows.get(n-2*j, ()) for second in rows.get(j, ())]


def normal(point):
    return point[0] % 4 == 1 and point[1] % 2 == 0


def normalize_sign(point):
    assert point[0] % 2 == 1 and point[1] % 2 == 0
    return point if normal(point) else tuple(-x for x in point)


def left_triple(point):
    a, b, c, d = point
    return a*d+b*c, 2*a*b-4*c*d, a*a-b*b+2*c*c-2*d*d


def right_triple(point):
    a, b, c, d = point
    return a*a+b*b-2*c*c-2*d*d, a*c-b*d, a*d+b*c


def primitive_total(n, discriminant):
    value = n
    for p in primes_through(n)[1:]:
        if n % p == 0:
            chi = 1 if pow(discriminant, (p-1)//2, p) == 1 else -1
            value = value//p*(p-chi)
    return value


def shell_checks():
    counts = Counter()
    for n in range(1, 66, 2):
        points = shell(n)
        sigma = sum(j for j in range(1, n+1) if n % j == 0)
        assert len(points) == 4*sigma
        counts["shell points"] += len(points)
        for triple, disc, units in ((left_triple, -2, 2), (right_triple, -1, 4)):
            triples = Counter(triple(p) for p in points if gcd(*triple(p)) == 1)
            assert set(triples.values()) == {units}
            assert sum(triples.values()) == 4*primitive_total(n, disc)
            counts["primitive triples"] += len(triples)
    for r in range(1, 20, 2):
        for s in range(1, 20, 2):
            left = [p for p in shell(r) if normal(p)]
            right = shell(s)
            seen = Counter(multiply(p, q) for p in left for q in right)
            target = shell(r*s)
            if gcd(r, s) != 1:
                assert max(seen.values()) > 1
                counts["negative controls"] += 1
                continue
            assert seen == Counter(target)
            counts["coprime products"] += len(seen)
            for w in target:
                # Direct inverse congruence on this entire small shell.
                candidates = [p for p in left if all(v % r == 0 for v in multiply(star(w), p))]
                assert len(candidates) == 1
                p = candidates[0]
                q = tuple(v//r for v in multiply(star(p), w))
                assert multiply(p, q) == w and norm(q) == s
    print("Factor and inverse controls", dict(counts))


def neighbors():
    counts = Counter()
    for t in range(8, 65, 8):
        r, s, n = t-1, t+1, t*t-1
        left = [p for p in shell(r) if normal(p)]
        right = [q for q in shell(s) if normal(q)]
        expected = {p for p in shell(n) if normal(p)}
        counts["factor inputs"] += len(left)+len(right)
        signed = defaultdict(list)
        for p, q in product(left, right):
            w = multiply(p, q)
            expected.remove(normalize_sign(w))
            assert norm(w) == n and gcd(*w) == gcd(*p)*gcd(*q)
            assert multiply(star(p), w) == tuple(r*j for j in q)
            u, v, w0 = left_triple(p)
            e, b, d = right_triple(q)
            assert 8*u*u+v*v+w0*w0 == r*r and e*e+8*(b*b+d*d) == s*s
            x, y, z_half = right_triple(w)
            assert z_half == u*e+v*b+w0*d
            z = 2*z_half
            assert x*x+8*y*y+2*z*z == n*n
            counts["all products"] += 1
            if gcd(u, v, w0)*gcd(e, b, d) > 1:
                assert gcd(n, z) > 1
                counts["common divisor rejected"] += 1
            if p[1] % 8 != 2:
                continue
            counts["oriented products"] += 1
            if z % 8:
                continue
            assert y % 2 and x % 8 == 3
            signed[z].append((abs(x), abs(y)))
            counts["multiple of eight"] += 1
            if gcd(n, z) == 1:
                counts["coprime"] += 1
                counts["imprimitive output"] += gcd(x, y) > 1
        assert not expected
        if t > 32:
            continue
        rows = two_squares(n)
        raw = Counter(bilinear(p+q) for j in range(n+1)
                      for p in rows.get(j, ()) for q in rows.get(n-j, ()))
        assert {z: m for z, m in raw.items() if z % 8 == 0} == {
            z: 16*len(pairs) for z, pairs in signed.items()}
        counts["four squares"] += sum(raw.values())
        for z in range(8, isqrt((n*n-1)//2)+1, 8):
            if gcd(n, z) != 1:
                continue
            pairs = theta(n*n-2*z*z)
            assert sorted(signed[z]) == sorted(signed[-z]) == sorted(pairs)
            counts["positive labels"] += 1
            counts["empty"] += not pairs
            counts["positive pairs"] += len(pairs)
    print("Neighbor controls", dict(counts))


if __name__ == "__main__":
    for check in (supply, shell_checks, neighbors):
        start = process_time()
        check()
        print(check.__name__, "CPU", process_time()-start)

