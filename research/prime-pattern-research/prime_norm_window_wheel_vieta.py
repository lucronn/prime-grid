"""Order reduction for signed reciprocal candidates by quadratic descent."""

from collections import Counter
from math import ceil, exp, isqrt, log, log1p, log2

from prime_norm_window_wheel_narrowfold import primes_to


R = 166_096_404
TOP = 6*2**2075-3
TRIAL = primes_to(65536)


def prime(n):
    assert isqrt(n) < 65536
    for p in TRIAL:
        if p*p > n:
            return True
        if not n % p:
            return False
    raise AssertionError("trial range exhausted")


def descend(a, x, b):
    k = a*a+x*x-b*a*x
    assert a >= x > 0 and 0 < k <= b+1
    length = 1
    while x:
        nxt = b*x-a
        assert 0 <= nxt < x and a*nxt == x*x-k
        a, x = x, nxt
        length += 1
    assert a*a == k
    return a, length


def orbits():
    stats = Counter()
    for b in range(3, 52, 2):
        x, y = 0, 1
        for n in range(2, 41):
            x, y = y, b*y-x
            assert (y % 2 == 0) == (n % 3 == 0)
            if n % 3 == 0:
                assert y % (b*b-1) == 0
            if b > 3:
                assert y & (y-1)
            for scale in (1, 2, 4):
                if scale*scale <= b+1:
                    assert descend(scale*y, scale*x, b) == (scale, n)
                    stats["constructed"] += 1
        for a in range(1, 257):
            for x in range(1, a+1):
                k = a*a+x*x-b*a*x
                if 1 <= k <= b+1:
                    h, n = descend(a, x, b)
                    left, right = 0, h
                    for _ in range(1, n):
                        left, right = right, b*right-left
                    assert (right, left) == (a, x)
                    stats["enumerated"] += 1
    for c in (8, 16, 32, 64, 128, 256):
        a, x, y = 8, 3, 21
        f, u = a*c, 3-c
        assert (1+x*f)*(1+y*f) == (a*f)**2+u*a*f+1
        assert u % 3 != 0
        stats["outside trace three"] += 1
    print("orbits", dict(stats))


def discriminant_splits(a, f, u):
    result = set()
    for k in range((1-a*u)//f, a*a):
        total = a*u+k*f
        if total < 2:
            continue
        delta = total*total-4*(a*a-k)
        if delta < 0:
            continue
        root = isqrt(delta)
        if root*root == delta and (total-root) % 2 == 0:
            result.add(((total-root)//2, (total+root)//2))
    return result


def composite_pass(a, c, u, x, y):
    f = a*c
    p, q = 1+x*f, 1+y*f
    n = p*q
    # The roots are only negative controls, constructed after trial division.
    roots = []
    for z in (p, q):
        b = next(b for b in range(2, z) if pow(b, (z-1)//2, z) == z-1)
        roots.append(pow(b, (z-1)//f, z))
    left, right = roots
    witness = left+p*((right-left)*pow(p, -1, q) % q)
    assert pow(witness, f//2, n) == n-1
    assert pow(witness, (a*f+u)*f//2, n) == n-1
    return n, witness, a, c, u, p, q


def origin_rule():
    cases = 0
    for bits in range(4, 11):
        c = 1 << bits
        for cutoff in (1, 2, 3, c//2, c-2):
            # 6o mod C takes every even residue exactly twice on [0,C).
            upper = 2*((cutoff+1)//2)
            actual = sum(3+6*o % c <= cutoff+2 for o in range(c))
            assert actual == upper
            cases += 1
    c = 1 << 1110
    assert TOP//c < 2**968 and 2**2048 % c == 0
    assert 2**968 * 2**142 == c
    print("origin controls, s, exponent of F", cases, (R-1110)//2, (R+1110)//2)


def grid():
    stats = Counter()
    examples = []
    for s in range(1, 13):
        a = 1 << s
        for i in range(1, 9):
            c = 1 << i
            f = a*c
            for u in range(-453, 454, 6):
                n = (a*f)**2+u*a*f+1
                if n <= 1:
                    stats["nonpositive"] += 1
                    continue
                splits = set()
                for x in range(1, (isqrt(n)-1)//f+1):
                    y, rem = divmod(a*a*f+a*u-x, 1+x*f)
                    if not rem:
                        assert x <= y and (1+x*f)*(1+y*f) == n
                        splits.add((x, y))
                if s <= 6 and i <= 3:
                    assert splits == discriminant_splits(a, f, u)
                    stats["second check"] += 1
                stats["positive N"] += 1
                stats["all splits"] += len(splits)
                if splits and u > 0:
                    d, b = divmod(u-3, c)
                    assert b+3 <= d+2
                    stats["origin rule"] += len(splits)
                for x, y in splits:
                    p, q = 1+x*f, 1+y*f
                    if q < 2**32 and prime(p) and prime(q):
                        assert p != q
                        examples.append(composite_pass(a, c, u, x, y))
                        stats["composite passes"] += 1
                if abs(u) < c:
                    stats["both signs"] += 1
                    assert not splits
                if a >= 32 and 0 < u < 23*c:
                    stats["extended"] += 1
                    assert not splits
                if a >= 64 and i % 2 == 0 and 0 < u < 47*c:
                    stats["even"] += 1
                    assert not splits
    print("split grid", dict(stats))
    positive = [row for row in examples if 0 < row[4] < row[2]**2*row[3]]
    print("positive passes", len(positive), sorted(positive or examples)[:3])


def exceptional():
    for modulus in (32, 64):
        residues = {x*x % modulus for x in range(modulus)}
        ds = [d for d in range(1, 49) if d % 3 == 2 and -d % modulus in residues]
        print("admissible d through 48, modulus", modulus, ds)
        assert ds[0] == 23
    reduced = []
    for b in (7, 13, 19, 25):
        for y in range(1, isqrt(23//(b-2))+1):
            for x in range(y, (b-1)*y+1):
                if x*x-b*x*y+y*y == -23:
                    reduced.append((b, x, y))
    assert reduced == [(25, 1, 1), (25, 24, 1)]
    a, b = 1, 1
    for _ in range(30):
        if b % 2 == 0:
            assert b % 24 == 0
        a, b = b, 25*b-a
    print("negative norm 23 terminal pairs", reduced)
    for c in (2, 8, 32, 128, 512):
        f, u = 32*c, 11+23*c
        p, q = 1+3*f, 1+349*f
        n = p*q
        assert u % 6 == 3 and n == (32*f)**2+u*32*f+1
        print("boundary", c, u, p, q, prime(p), prime(q))


def direct_grid():
    best = None
    primes = TRIAL[1:54]
    assert primes[-1] == 251
    tables = {p: {k*k % p for k in range(p)} for p in primes}
    for bits in range(2074, 2063, -2):
        s = (R-bits)//2
        max_d = TOP >> bits
        a2 = {p: pow(2, 2*s, p) for p in primes}
        second = {p: (1 << (s % (p-1)))**2 % p for p in primes}
        assert a2 == second
        counts = Counter()
        remaining = []
        for d in range(2, max_d+1, 3):
            if all((x*x+d) % 64 for x in range(32)):
                continue
            counts["d"] += 1
            for b in range(7, d+3, 6):
                counts["traces"] += 1
                for p in primes:
                    delta = ((b*b-4)*a2[p]-4*d) % p
                    if delta not in tables[p]:
                        check = (second[p]*(b*b-4)-4*d) % p
                        assert pow(check, (p-1)//2, p) == p-1
                        counts["removed"] += 1
                        break
                else:
                    remaining.append((d, b))
        assert counts["traces"] == counts["removed"]+len(remaining)
        print("direct", bits, s, max_d, dict(counts), "unresolved", len(remaining),
              remaining[:4])
        if not remaining:
            best = s
    return best


def powers():
    stats = Counter()
    for r in range(5, 13):
        l = 1 << r
        for s in range(1, (r-1)//2+1):
            a = 1 << s
            f, c = l//a, l//(a*a)
            for u in range(-27, 28, 6):
                if abs(u) >= c:
                    continue
                n = l*l+u*l+1
                label = prime(n)
                stats["cases"] += 1
                stats["prime cases"] += label
                exponent = f*(l+u)//2
                for base in (3, 6):
                    value = pow(base, exponent, n)
                    assert value != n-1
                    assert pow(value, a, n) == pow(base, (n-1)//2, n)
                    assert (pow(value, a, n) == n-1) == label
                    stats["restored"] += 1
                if label and n <= 2**15:
                    count = sum(pow(x, exponent, n) == n-1 for x in range(1, n))
                    assert count == exponent == (n-1)//(2*a)
                    stats["all base cases"] += 1
                    stats["bases"] += n-1
                    stats["passes"] += count
    print("powers", dict(stats))


def prices(s):
    old, short = 2*R-1, 2*R-1-s
    price = .0066899224
    print("order bits, original, reduced, fraction", R-s, old, short, s/old)
    p = exp(.5772156649015329)*log2(1448*2**57)/(2*R+1)
    trials = ceil(log(.5-.002002)/log1p(-p))
    print("ideal final-list trials", trials, "rate", p)
    for steps in (old, short):
        primary = steps*price+2*2078*.001+1
        replay = steps*price+3*2078*.001+1
        print("steps, primary and replay days, ideal years", steps, primary/86400,
              replay/86400, (trials*primary+replay+75*86400)/(365.25*86400))


if __name__ == "__main__":
    orbits()
    origin_rule()
    grid()
    exceptional()
    best = direct_grid()
    powers()
    prices(best)
