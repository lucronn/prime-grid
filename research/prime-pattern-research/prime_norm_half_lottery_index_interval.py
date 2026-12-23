"""Screened interval means, reversible CRT joins and finite prime-count prices."""

from bisect import bisect_left
from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd, isqrt, log, prod, sqrt

import numpy as np

from prime_norm_half_lottery_common_guard import START, UNIT, ceildiv, census
from prime_norm_half_lottery_packed_residues import character, signed_lists
from structure import primes_through


def local_count(n, p):
    assert n % p
    return (p-character(-3, p)+1+character(n, p))//2


def local_mean(p):
    return Fraction((p-1)*(p+1-character(-3, p)), 2*p*p)


def mixed(p):
    return (1+1/sqrt(p)+2/p)/(1-1/p)


def allowed(n, u, p):
    squares = np.zeros(p, dtype=bool)
    residues = np.arange(p)
    squares[3*residues**2 % p] = True
    return (n % p != 0) & squares[(n-4*(6*u-1)**2) % p]


def check_modes():
    counts = Counter()
    ratios = Counter()
    for p in primes_through(61)[2:]:
        a = np.arange(p)[:, None]
        v = np.arange(p)[None, :]
        values = allowed(13+96*a, 27+32*v, p)
        assert Fraction(int(values.sum()), p*p) == local_mean(p)
        amplitudes = np.abs(np.fft.fft2(values))/values.sum()
        for k, m in product(range(p), repeat=2):
            if k and m:
                kind, bound = "mixed", mixed(p)/p
            elif k:
                kind, bound = "start", 5/p
            elif m:
                kind, bound = "index", 3/p**2
            else:
                counts["constant fails"] += int(amplitudes[0, 0] > 3/p**2)
                continue
            assert amplitudes[k, m] <= bound+1e-12
            ratios[kind] = max(ratios[kind], float(amplitudes[k, m]/bound))
            counts[kind] += 1
    assert counts["constant fails"]
    print("modes", dict(counts), dict(ratios))


def rectangle(wheel, extra):
    p1, p2 = extra
    period = p1*p2
    length = 3*period+7
    span = wheel*(2*period+1)+3
    step = 6*2**9*wheel
    first = -1+step*17
    u = np.arange(span)-span//2
    base = np.ones(span, dtype=bool)
    for p in primes_through(wheel):
        if wheel % p == 0:
            base &= allowed(first, u, p)
    u = u[base]
    weights = np.bincount(u % period, minlength=period)
    starts = np.arange(length)[:, None]
    n = first+step*starts
    residues = np.arange(period)[None, :]
    table = allowed(n, residues, p1) & allowed(n, residues, p2)
    totals = table @ weights
    for a in (0, 1, length//2, length-1):
        direct = all_allowed(first+step*a, u, extra)
        assert totals[a] == direct.sum()
    density = prod(local_mean(p) for p in extra)
    error = abs(Fraction(int(totals.sum()), length*len(u))/density-1)
    vmin = span//wheel
    factor = 1+log(period)
    edges = factor*(6**len(extra)/length+prod(1+3/p for p in extra)/vmin)
    cross = factor**2*prod(6+3/p+p*mixed(p) for p in extra)/(length*vmin)
    assert error <= edges+cross
    assert Fraction(int(table[:period].sum()), period**2) == density
    singular = first+p1*step*starts[:period]
    broken = all_allowed(singular, residues, extra)
    failure = Fraction(int(broken.sum()), period**2) != density
    print("rectangle", wheel, period, len(u), int(totals.sum()),
          float(error), edges+cross, "singular fails", failure)
    return failure


def all_allowed(n, u, primes):
    result = True
    for p in primes:
        result = result & allowed(n, u, p)
    return result


def crt_blocks(n, primes):
    wheel = prod(primes)
    blocks = []
    for p in primes:
        cofactor = wheel//p
        unit = cofactor*pow(cofactor, -1, p)
        permitted = [u for u in range(p)
                     if character(3*(n-4*(6*u-1)**2), p) >= 0]
        assert len(permitted) == local_count(n, p)
        blocks.append(sorted(u*unit % wheel for u in permitted))
    return blocks


def pair_list(a, b, wheel):
    return sorted((i+j) % wheel for i in a for j in b)


def two_lists(blocks, wheel, span):
    first = pair_list(*blocks[:2], wheel)
    second = pair_list(*blocks[2:], wheel)
    for x in first:
        for origin in (0, wheel):
            low = bisect_left(second, origin-x)
            high = bisect_left(second, origin+span-x)
            for j in range(low, high):
                yield x+second[j]-origin


class Cursor:
    """Merge cyclically shifted sorted rows. Scan tiny row fronts in the replay."""

    def __init__(self, a, b, wheel):
        self.a, self.b, self.wheel = a, b, wheel
        self.offsets = [bisect_left(b, wheel-x) for x in a]
        self.positions = [0]*len(a)

    def item(self, row, index):
        j = (self.offsets[row]+index) % len(self.b)
        return (self.a[row]+self.b[j]) % self.wheel

    def front(self):
        return min(((self.item(i, j), i) for i, j in enumerate(self.positions)
                    if j < len(self.b)), default=(2*self.wheel, None))

    def advance(self):
        value, row = self.front()
        self.positions[row] += 1
        return value

    def reverse(self):
        _, row = max((self.item(i, j-1), i) for i, j in enumerate(self.positions) if j)
        self.positions[row] -= 1


def four_lists(blocks, wheel, span, stats):
    # Descend on the left and advance on the right, so both window ends increase.
    for origin in (0, wheel):
        left = Cursor(*blocks[:2], wheel)
        right = Cursor(*blocks[2:], wheel)
        left.positions = [len(left.b)]*len(left.a)
        for _ in range(len(left.a)*len(left.b)):
            left.reverse()
            x = left.front()[0]
            while right.front()[0] < origin-x:
                right.advance()
                stats["skips"] += 1
            emitted = 0
            while right.front()[0] < origin+span-x:
                yield x+right.advance()-origin
                emitted += 1
            for _ in range(emitted):
                right.reverse()
            stats["reversals"] += emitted
            if origin:
                stats["wraps"] += emitted


def check_reads():
    primes = (5, 7, 11, 17)
    wheel = prod(primes)
    stats = Counter()
    for clip in (95, 233, 667, 1331):
        _, vertical = signed_lists(clip)
        for s in range(clip-40, clip+1):
            n = 96*s+31
            candidates = range(-isqrt(s)-1, isqrt(s)+2)
            signed = [u for u in candidates if u*(3*u-1)//2 <= s]
            expected = sum(s-u*(3*u-1)//2 in vertical for u in signed)
            if gcd(n, wheel) > 1:
                stats["screened"] += 1
                continue
            blocks = crt_blocks(n, primes)
            low, span = signed[0], len(signed)
            blocks[0] = sorted((x-low) % wheel for x in blocks[0])
            pair_hits = sorted(two_lists(blocks, wheel, span))
            streamed = sorted(four_lists(blocks, wheel, span, stats))
            direct = [int(u)-low for u in np.array(signed)[all_allowed(n, np.array(signed), primes)]]
            assert pair_hits == streamed == direct
            found = 0
            for index in streamed:
                u = index+low
                discriminant = 32*(s-u*(3*u-1)//2)+9
                root = isqrt(discriminant)
                if root*root == discriminant:
                    assert root % 16 in (3, 13)
                    found += 1
                    stats["wrong sign"] += root % 16 != 3
            assert found == expected
            stats["slots"] += 1
            stats["empty"] += not streamed
            stats["sites"] += found
    assert all(stats[k] for k in ("empty", "wraps", "wrong sign"))
    print("retrieval", dict(stats))


def price():
    small = range(114_000_000, 116_000_001, 25_000)
    large = range(219_000_000, 224_000_001, 25_000)
    inherited = 38_375_000
    full = 230_250_000
    # Use the earlier wheel boundaries too, so the new log bins refine them.
    ends = {*small, *large, 7, 53, 367, 65537,
            *range(38_000_000, 38_500_001, 25_000),
            *range(230_000_000, full+1, 25_000)}
    split, inert = census(1, ends), census(5, ends)

    def bracket(x):
        h, lo, hi = [split[x][i]+inert[x][i] for i in range(3)]
        return h, lo//UNIT, ceildiv(hi, UNIT)

    ulo, uhi = 166096400, 166096401
    assert 3*1024**2 > 4*401409 > 3*512**2
    h0, _, ghi = bracket(inherited)
    hmax, _, whi = bracket(full)
    t = hmax-h0
    assert t == 10314948 and whi <= 332183723
    assert 6194**2 < inherited
    p = inherited
    c = (1+Fraction(1, 6194)+Fraction(2, p))/(1-Fraction(1, p))
    assert c+Fraction(6, p)+Fraction(3, p*p) < 1+Fraction(1, 6000)
    assert t*1000 < 2500*6000*693
    vbits = ulo-ghi-1
    assert max(28+3*t-START, 28+11-vbits, 56+2500+whi+1-START-ulo) < -7101

    def prices(x):
        h, lo, hi = bracket(x)
        hits = uhi-h+11
        pair = ceildiv(hi-h+11, 2)+27
        block = ceildiv(hi-h+11, 4)+21
        return (max(hits, pair), hits, pair, block, (lo-h-4)//4)

    direct = max(x for x in small if bracket(x)[2] <= ulo)
    best = min(large, key=lambda x: prices(x)[0])
    for x in (direct, direct+small.step, best-large.step, best, best+large.step, full):
        h, lo, hi = bracket(x)
        print("cost", x, (h, lo, hi), "hit lower", ulo-h-4,
              "max/hits/pairs/block/block lower", prices(x))
    assert 4*320*10**9*8*17_611_740 < 2**68


if __name__ == "__main__":
    check_modes()
    assert sum(rectangle(g, e) for g, e in ((5, (11, 13)), (7, (11, 17)), (35, (13, 17)))) > 0
    check_reads()
    price()
