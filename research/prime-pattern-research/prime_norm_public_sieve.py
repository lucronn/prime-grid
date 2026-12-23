"""Finite checks for a public sieve and 22 interval-existence replies."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, gcd, isqrt, prod


def exp_partial(x, degree=70):
    term = total = F(1)
    for j in range(1, degree+1):
        term *= x/j
        total += term
    return total


def margins():
    k, q, y, length = 166096420, 2**44, 2**25, 2**21
    log2_lower = F(69314, 100000)
    eta = {b: 1/(2*(b*log2_lower)**2) for b in (25, 32)}
    sigma = F(783348, 10**6)
    assert F(25, 32)*(1+eta[25])/(1-eta[32]) < sigma
    assert F(32, 25)*(1+eta[32])/(1-eta[25]) < exp_partial(F(251, 1000), 5)
    assert 2*F(25, 12)*F(q, q-1) < F(417, 100)
    assert exp_partial(F(183, 10)) > F(k-44, 2)
    assert F(417, 100)+8/((k-44)*log2_lower)+8*F(183, 10) < 151
    assert F(151, q)+F(1, q//2-2)+F(1, y*y)+F(1, 2**400) < F(154, q)

    h, b = 8192, 32768
    assert 3*251*h*4 < (b+1)*1000 and 2*(b+1) > 65536
    assert (b+1).bit_length()+45*b <= 1474576
    assert 22+h+max(-65536, 1474577-k-368) < -102
    u, v, c = F(28062076, 10**8), F(281715, 10**6), F(7936333, 10**8)
    misses, overflow, total = F(1), F(0), 0
    for n, cap in [(2671771, length), (1335885, length//2), (1335885, length//2)]:
        assert n < 2*length and F(n, cap-h) < 2
        total += n
        misses *= 1-F(n, length)*u+F(comb(n, 2), length**2)*c
        x = F(n, cap)*sigma - 1
        assert -1 < x < 0
        exponent = h*(x-x*x/2)+(F(1, cap)-F(1, n))*comb(h, 2)/(1-F(h, cap))
        assert exponent < 0
        overflow += F(n, length)*v/exp_partial(-exponent)+F(1, 2**100)
    extra = F(154*total, q)
    assert total == 5343541 and 1-misses > F(50436108, 10**8)
    assert extra < F(4678, 10**8) and overflow < F(2532, 10**8)
    floor = 1-misses-overflow-extra-F(2002, 10**6)-F(1, 2**60)
    assert floor > F(50228, 10**5)
    print("union, overflow, extra, net", *(float(x) for x in (1-misses, overflow, extra, floor)))

    limit = 244000000
    assert F(125506, 100000)*2**32/(32*log2_lower) < limit
    assert (limit+2**20-1)//2**20 == 233
    for micros in (100, 1000):
        cost = F(2**31*10+limit*(micros*1000+50), 10**9)+F(2671771, 1000)
        print("sieve seconds, hours per reply", float(cost),
              *(float((allowance-cost)/(22*3600)) for allowance in (16205116, 17728234)))


def prime(n):
    return n >= 2 and all(n % p for p in range(2, isqrt(n)+1))


def remainders(n, primes):
    if len(primes) == 1:
        return [n % primes[0]]
    mid = len(primes)//2
    left, right = primes[:mid], primes[mid:]
    return remainders(n % prod(left), left)+remainders(n % prod(right), right)


def strikes(anchor, step, width, primes, stats):
    kept = set(range(width))
    for p, a, s in zip(primes, remainders(anchor, primes), remainders(step, primes), strict=True):
        assert (a, s) == (anchor % p, step % p)
        if s:
            kept.discard((-a*pow(s, -1, p)) % p)
        elif not a:
            kept.clear()
            stats["all hit"] += 1
        else:
            stats["none hit"] += 1
    return kept


def clipped(stats):
    primes = (7, 11, 13, 17)
    slots, slopes = range(6), range(9, 25)
    for a, delta in product(range(16), slopes):
        anchor, step = 127+480*a, 480*delta
        kept = strikes(anchor, step, 6, primes, stats)
        assert kept == {j for j in slots if gcd(anchor+j*step, prod(primes)) == 1}
        stats["rows"] += 1
    for i in slots:
        for z in range(i*9, i*24+16):
            first = 127+480*z
            if not prime(first):
                continue
            valid = [d for d in slopes if 0 <= z-i*d < 16]
            if not valid:
                continue
            for pair in combinations([j for j in slots if j != i], 2):
                bad = {p: {-first*pow(480*(j-i), -1, p) % p for j in pair} for p in primes}
                assert all(len(res) == 2 and 0 not in res for res in bad.values())
                direct = sum(all(gcd(first+480*(j-i)*d, prod(primes)) == 1 for j in pair)
                             for d in valid)
                unrestricted = sum(all(d % p not in bad[p] for p in primes) for d in slopes)
                stats["clip required"] += direct != unrestricted
                partial = 0
                for j in range(5):
                    for group in combinations(primes, j):
                        observed = sum(all(d % p in bad[p] for p in group) for d in valid)
                        assert abs(observed-F(len(valid)*2**j, prod(group))) <= 2**j
                        partial += (-1)**j*observed
                    assert (-1)**j*(partial-direct) >= 0
                assert partial == direct
                stats["companion cases"] += 1
    assert stats["all hit"] and stats["none hit"] and stats["clip required"]


def descent(stats):
    for mask in product(range(3), repeat=6):
        kept = [i for i, state in enumerate(mask) if state]
        hits = {i for i, state in enumerate(mask) if state == 2}
        for root in (False, True):
            stats["masks"] += 1
            if root and not hits:
                continue
            if not kept or len(kept) > 4:
                stats["abort"] += 1
                continue
            block = kept
            replies = int(root)
            while len(block) > 1:
                split = len(block)//2
                left = block[:split]
                positive = any(i in hits for i in range(left[0], left[-1]+1))
                assert positive == bool(hits.intersection(left))
                block = left if positive else block[split:]
                replies += 1
            assert replies <= 2+int(root) and (block[0] in hits) == bool(hits)
    for n in range(5, 13):
        for cap in range(2, n):
            for h in range(1, cap+1):
                for others in range(n):
                    assert (others >= cap)*comb(cap, h) <= comb(others, h)
                    stats["factorial bounds"] += 1


def blocks(stats):
    for t in range(3, 10):
        q = 2**t
        for p in range(3, 130, 2):
            if not prime(p):
                continue
            v, order = 1, None
            for e in range(1, 129):
                v = v*p % q
                if order is None and v in (1, q-1):
                    order = e
                    assert order & (order-1) == 0
                assert bool(order and e % order == 0) == (pow(p, e, q) in (1, q-1))
                if e == 2 and v in (1, q-1):
                    assert p % (q//2) in (1, q//2-1)
                stats["prime powers"] += 1


if __name__ == "__main__":
    margins()
    counts = Counter()
    clipped(counts)
    descent(counts)
    blocks(counts)
    print(dict(counts))
