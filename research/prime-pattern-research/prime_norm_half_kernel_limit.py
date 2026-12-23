"""Count tangent multiplicities and independently replay square-modulus completion."""

from collections import Counter, defaultdict
from cmath import exp
from itertools import product
from math import gcd, pi, prod

from prime_norm_half_jump import first, second


def graph(modulus, target):
    partner = defaultdict(list)
    for s in range(modulus):
        partner[second(s) % modulus].append(s)
    return [(r, s) for r in range(modulus)
            for s in partner[(target-first(r)) % modulus]]


def chart(x, y, prime, modulus):
    if x % prime:
        return 1, y*pow(x, -1, modulus) % modulus
    if y % prime:
        return x*pow(y, -1, modulus) % modulus, 1
    return None


def powers():
    stats = Counter()
    for prime in (2, 3, 5, 7, 11, 13, 17, 19):
        q = prime
        while q <= 512:
            for a in range(0, 36, 3):
                n = 31+32*a
                points = graph(q, a)
                ratio = Counter(chart(4*r+1, 48*s+9, prime, q) for r, s in points)
                if n % prime == 0:
                    stats["singular"] += ratio[None] > 0
                    stats["exceptional fiber"] += max(ratio.values(), default=0) > 2
                    continue
                assert None not in ratio
                expected = min(4, q) if prime == 2 else 6 if prime == 3 else 2
                assert set(ratio.values()) == {expected}
                if prime == 2:
                    fine = Counter(chart(4*r+1+2*q, 48*s+9, 2, 4*q) for r, s in points)
                    assert max(fine.values()) == 1 and len(fine) == q
                    stats["fine dyadic"] += len(fine)
                elif prime == 3:
                    assert len(points) == 2*q
                    stats["sixfold"] += len(ratio)
                else:
                    assert len(points)*prime == q*(prime-(1 if prime % 3 == 1 else -1))
                    stats["twofold"] += len(ratio)
                stats["panels"] += 1
            q *= prime
    assert stats["singular"] and stats["exceptional fiber"]
    print("prime powers", dict(stats))


def completion():
    stats = Counter()
    for length in (4, 8, 12, 16, 20, 28, 36, 40, 52, 60, 100, 140, 180, 196):
        q = length*length
        primes = [p for p in (5, 7, 13) if length % p == 0]
        for a in (0, 3, 9):
            if gcd(31+32*a, q) != 1:
                continue
            low = graph(length, a)
            full = graph(q, a)
            assert len(full) == length*len(low)
            for u, v in ((0, 0), (1, 0), (0, 1), (1, 1), (1, -3), (4, 12),
                         (7, 7), (15, 3), (length, 0), (length, length+4), (q-1, q-1)):
                d = gcd(u, v, length)
                sub = length//d
                survivors = [(r, s) for r, s in low
                             if (u*(48*s+9)-v*(4*r+1)) % length == 0]
                bound = gcd(4, sub)*(6 if sub % 3 == 0 else 1)
                bound *= prod(2 for p in primes if sub % p == 0)
                assert len(survivors) <= bound*len(low)//len(graph(sub, a))
                assert len(survivors) <= 24*2**len(primes)*d
                direct = sum(exp(2j*pi*((u*r+v*s) % q)/q) for r, s in full)
                complete = 0j
                for r, s in survivors:
                    alpha, beta = 4*r+1, 48*s+9
                    c = next(t for t in range(length) if (alpha*t-u) % length == 0
                             and (beta*t-v) % length == 0)
                    carry = (a-first(r)-second(s))//length
                    phase = (u*r+v*s+length*c*carry) % q
                    complete += length*exp(2j*pi*phase/q)
                assert abs(complete-direct) < 1e-8*length
                stats["sums"] += 1
                stats["axis"] += (u == 0) != (v == 0)
                stats["imprimitive"] += 1 < d < length
                stats["survivors"] += len(survivors)
                stats["need d"] += len(survivors) > bound
    assert stats["need d"] and stats["imprimitive"]
    print("completion", dict(stats))


def margins():
    k, cut = 166_096_420, 109_000_000
    omega = 2_063_687+(cut-48_000_000)//25
    # For p<16 use e+1 <= 16 p^(e/4), including e=0.
    for e in range(32):
        assert (e+1)**4 <= 16**4*2**e
    assert 6*4 <= 24 and (33/32)**4 < 2
    # R/Q axis factor removes the divisor count for t=log2 T >= 96 million.
    assert k-7*96_000_000//4+26 < 0
    assert 3*cut+omega+256 < 2*k-7
    assert 3*96_000_000+omega+96_000_000//4+256 < 2*k-7
    assert 2*k-7-2*cut-26 > 106_740_000
    assert cut-(omega+1)//2-32 > 106_740_000
    print("odd count cap", omega, "margins", 2*k-7-3*cut-omega-256,
          2*k-7-2*cut-26, cut-(omega+1)//2-32)


if __name__ == "__main__":
    powers()
    completion()
    margins()
