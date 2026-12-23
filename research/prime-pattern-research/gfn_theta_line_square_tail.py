"""Uniform square tail, complete-period controls and simultaneous cut costs."""

from collections import Counter
from decimal import Decimal as D, localcontext
from math import gcd, isqrt, prod

from gfn_theta_line_lift_price import BITS, DAY, K, PANEL, TARIFF, YEAR, Y, score
from gfn_theta_line_linear import FLOOR


def period_checks():
    for primes in ((5,), (5, 7), (5, 7, 11)):
        P = prod(primes)
        M = 8*P
        phi = prod(p-1 for p in primes)
        roots = Counter(pow(f, -2, M) for f in range(1, M) if gcd(f, M) == 1)
        allowed = [q for q in range(1, M) if q % 8 == 1 and
                   all(pow(q, (p-1)//2, p) == 1 for p in primes)]
        assert sorted(roots) == allowed and len(roots) == phi >> len(primes)
        assert set(roots.values()) == {4 << len(primes)}
        count = 0
        for q in range(1, 4*M+1):
            count += roots[q % M]
            assert count <= (q//M+1)*4*phi
            if q > M:
                assert count < q
        print("P, eligible classes, roots per class, endpoint checks",
              P, len(allowed), roots[1], 4*M)


def radical(n):
    r = 1
    p = 2
    while p*p <= n:
        if n % p == 0:
            r *= p
            while n % p == 0:
                n //= p
        p += 1
    return r*n


def compare(H, size, wheel, stats):
    high = 3*size-2
    assert H % 3 == 1 and high <= wheel
    pairs = {k: [(1, 1+H*k)] for k in range(1, high+1, 3)}
    for d in range(wheel+1, isqrt(1+H*high)+1):
        if gcd(H, d) > 1:
            continue
        k = -pow(H, -1, d) % d
        if k in pairs and d*d <= 1+H*k:
            pairs[k].append((d, (1+H*k)//d))
    cuts = (1, wheel+2, 2*wheel+1, 4*wheel+1)
    for k, found in pairs.items():
        n = 1+H*k
        literal = [(d, n//d) for d in range(1, isqrt(n)+1) if n % d == 0]
        assert found == literal
        stats["labels"] += 1
        squarefree = radical(n) == n
        stats["squareful"] += not squarefree
        stats["ordinary errors"] += len(found) > 1 and len(found) % 2
        rad_pairs = [(radical(a), radical(b)) for a, b in literal if gcd(a, b) == 1]
        for X in cuts:
            assert X*X < n
            low = sum(a <= X for a, b in found)
            high_count = sum(a > X for a, b in found)
            low_rad = sum((r <= X)+(s <= X) for r, s in rad_pairs)
            high_rad = sum(min(r, s) > X for r, s in rad_pairs)
            discrepancy = (low, high_count) != (low_rad, high_rad)
            stats["cut errors"] += discrepancy
            if squarefree:
                assert not discrepancy
                assert (low+high_count) % 2 == int(len(found) == 1)
                stats["clean cuts"] += 1
    stats["panels"] += 1
    stats["prefixes"] += size+1


def panels():
    for primes, s, limit in (((5,), 10, 120), ((5, 7), 11, 120),
                             ((5, 7, 11), 12, 60), ((5, 7, 11, 13), 13, 24)):
        stats = Counter()
        for w in range(1, limit, 2):
            H = (prod(primes)*w) << s
            if H % 3 == 1:
                compare(H, (primes[-1]+2)//3, primes[-1], stats)
        print("Wheel", primes[-1], stats)
        assert stats["clean cuts"]
        if primes[-1] == 5:
            assert stats["cut errors"]


def prices():
    W, cut = 110_740_000, 110_732_000
    cofactor = BITS-2*cut
    assert 96_987_712+3 < cofactor < W-191 and cut < W-192
    assert 110_000_000+95_000_000 > (BITS+1)//2
    assert 111_084_374 > W and K < 1 << 24
    expected = D(PANEL)/(D(".031")*Y*(W-384)*D(".69314"))+D(PANEL)*D(2)**-191
    print("Large cofactor bits, ordinary risk", cofactor, expected)
    assert expected < D("3.4e-8")
    tail = 2*D("1.25506")/(Y*26*D(".69314"))-D(3957809)/Y**2+D(2)**-191

    def net(n, rho):
        return score(n, rho, D(".15"))-n*tail

    print("Square risk per slot, at original size", tail, PANEL*tail)
    for rho in (D(1), D(".99")):
        print("Density, ordinary, squarefree 5420000 and 5560000",
              rho, score(PANEL, rho, D(".15"))-expected, net(PANEL, rho), net(5560000, rho))
    lo, hi = PANEL, (2**24+1)//3
    assert net(lo, D(".99")) < FLOOR <= net(hi, D(".99"))
    while lo+1 < hi:
        mid = (lo+hi)//2
        if net(mid, D(".99")) >= FLOOR:
            hi = mid
        else:
            lo = mid
    print("Squarefree threshold, preceding and passing", hi, net(lo, D(".99")), net(hi, D(".99")))
    assert 3*hi-2 < 1 << 24
    proof = (2*BITS-112_000_000)*2*TARIFF
    left = YEAR-75*DAY-2*proof
    for n in (PANEL, hi, 5560000):
        print("n, seconds remaining, marginal", n, left, left/(n-1))


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 40
        prices()
        period_checks()
        panels()
