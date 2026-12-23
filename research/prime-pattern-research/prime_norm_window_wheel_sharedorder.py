"""Integer checks for the fresh-base bounds in the shared-order study."""

from array import array
from collections import Counter
from math import ceil, comb, exp, factorial, gcd, lcm, log, log1p, log2, prod

from prime_norm_window_wheel_vieta import prime


R = 166_096_404
PANEL = 2**27
TRIALS = 1_926_362
SQUARE = .0066899224
YEAR = 365.25*86400


def energy(l):
    counts = array("H", [0])*(l*l+1)
    value = 0
    for x in range(1, l+1):
        for y in range(1, l+1):
            z = x*y
            value += 2*counts[z]+1
            counts[z] += 1
    totient = list(range(l+1))
    for p in range(2, l+1):
        if totient[p] == p:
            for j in range(p, l+1, p):
                totient[j] -= totient[j]//p
    exact = l*l+2*sum(totient[j]*(l//j)**2 for j in range(2, l+1))
    assert value == exact and value <= 2*l*l*(1+log(l))
    return value


def endpoints():
    stats = Counter()
    fixed = []
    for r in range(4, 11):
        l = 1 << r
        moment = energy(l)
        b = max(3, r//2)
        k = (2*r-1)//b
        small = [x for x in range(2, 1 << b) if prime(x)]
        assert max(small)**k < l*l
        for u in range(3, min(l, 46), 6):
            m = l+u
            n = l*m+1
            if not prime(n):
                continue
            stats["labels"] += 1
            for odd in (1, 3, 5, 7, m):
                for level in range(r):
                    e = odd << level
                    for c in (1, 3):
                        target = -pow(c, -e, n) % n
                        for t in (1, 2):
                            d = e*t
                            h = gcd(d, n-1)
                            size = h if pow(target, (n-1)//h, n) == 1 else 0
                            if r <= 6:
                                full = sum(pow(c*x**t, e, n) == n-1 for x in range(1, n))
                                assert full == size
                                stats["full draws"] += n-1
                                stats["full checks"] += 1
                            hits = [x for x in range(1, l+1) if pow(x, d, n) == target]
                            count = len(hits)
                            assert count <= size and count**4 <= h*moment
                            winners = set(hits)
                            good = sum(x in winners for x in small)
                            assert comb(good+k-1, k) <= h
                            if count:
                                assert all(pow(c*x**t, e, n) == n-1 for x in hits)
                                if l <= 128:
                                    assert len({x*y for x in hits for y in hits}) <= h
                                    stats["product checks"] += 1
                                stats["nonempty"] += 1
                            stats["interval draws"] += l
                            stats["prime draws"] += len(small)
                            stats["checks"] += 1
                            stats["prime hits"] += good
                    if level == r-1 and odd < m:
                        for base in (3, 6):
                            if pow(base, e, n) == n-1:
                                fixed.append((m//gcd(m, odd), n, base, e, r, u))
    print("cosets", dict(stats))
    print("fixed exceptions", len(fixed), sorted(fixed, reverse=True)[:4])


def group_tests():
    stats = Counter()
    for r in (8, 13, 22, 31):
        l = 1 << r
        for offset in (0, 5, 31):
            for n in (7, 16, 31, 48):
                m = [l+3+6*(offset+64*i) for i in range(n)]
                for i, a in enumerate(m):
                    for j in range(i):
                        assert (i-j) % gcd(a, m[j]) == 0
                        stats["pairs"] += 1
                for part in (1, 2, 3, 7):
                    for thin in (1, 2, 5):
                        groups = [range(j, n, part) for j in range(part)]
                        groups = [[i for i in group if (i+offset) % thin != 1]
                                  for group in groups]
                        groups = [group for group in groups if group]
                        for partial in (False, True):
                            overlap, product, joint = 1, 1, 1
                            used = 0
                            for group in groups:
                                full = l*lcm(*(m[i] for i in group))
                                d = full if not partial else full//(l//2)//m[group[0]]
                                hits = [gcd(d, l*m[i]) for i in group]
                                odd = [gcd(d, m[i]) for i in group]
                                removed = prod(odd)//lcm(*odd)
                                assert prod(hits) <= d*l**(len(group)-1)*removed
                                overlap *= removed
                                product *= prod(hits)
                                joint *= d
                                used += len(group)
                            assert factorial(n-1) % overlap == 0
                            assert product <= joint*l**(used-len(groups))*factorial(n-1)
                            stats["schedules"] += 1
        offset5 = next(j for j in range(5) if (l+3+6*j) % 5 == 0)
        a = l+3+6*offset5
        assert gcd(a, a+6*64*5) == 5
        stats["bad stride"] += 1
    print("group checks", dict(stats))


def pricing():
    bits = 2048
    k = (2*R-1)//bits
    interval = (log2(2*(1+R*log(2)))-320)/4
    primes = log2(k*bits*log(2))+2*R/k-96-bits
    print("k, incidence and union log2", k, interval, 49+interval, primes, 49+primes)
    assert R*log(2) < 2**27-1 and interval < -73
    assert 7*k*bits*8 < 10*7*2**28 and 8*(2*R-k*bits) < k
    assert 2*7**8 < 8**8
    assert primes < -68
    print("random input bytes per panel visit", (R+7)//8, bits//8)
    print("draw bytes if reused on 2^22 visits", ((R+7)//8)*2**22, bits//8*2**22)
    rate = exp(.5772156649015329)*log2(1448*2**57)/(2*R+1)
    for union in (0, 2**-24, 2**-19):
        print("union credit, trials at same loss", union,
              ceil(log(.5-.002002+union)/log1p(-rate)))
    original = 2*R-1
    replay = original*SQUARE+2078*.003+1
    for deficit in (320, 96*k):
        assert 3*R-2*deficit-27 > 2*R+2100
        print("deficit, one-chain floor, shareable pair floor",
              deficit, 2*R-deficit, 3*R-2*deficit-27)
        for groups in (TRIALS, 1):
            # Distinct singleton groups have zero overlap exactly.
            debit = 0 if groups == TRIALS else (PANEL-1)*27
            steps = TRIALS*(2*R-deficit)-(TRIALS-groups)*R-debit
            years = (steps*SQUARE+replay+75*86400)/YEAR
            print("groups, steps, relative work, priced floor years", groups, steps,
                  steps/(TRIALS*original), years)


if __name__ == "__main__":
    endpoints()
    group_tests()
    pricing()
