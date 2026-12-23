"""Check exact row comparisons, clipping and the finite GRH margins."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import gcd, isqrt


def log_bounds(value):
    ratio = (value - 1) / (value + 1)
    assert 0 <= ratio < 1
    n = 24
    low = sum(2 * ratio**j / j for j in range(1, 2*n, 2))
    return low, low + 2 * ratio**(2*n+1) / ((2*n+1) * (1-ratio**2))


def margins():
    k, width = 166096420, 2**21
    h = 2*k
    log2 = F(693, 1000)
    assert log_bounds(F(2))[0] > log2

    def error(power):
        return 1 / (2 * (power * log2)**2)

    lo = width * F(1781, 1000) * 25 * (1-error(25)) / (h+1)
    hi = width * F(1782, 1000) * 25 * (1+error(25)) / (h-28)
    low, high = F(2806, 10000), F(2818, 10000)
    assert lo > low and hi < high
    ratio_lo = F(96, 29) * (1-error(96)) / (1+error(29))
    ratio_hi = F(96, 29) * (1+error(96)) / (1-error(29))
    assert log_bounds(ratio_lo)[0]-F(k+401, 29*2**29) > F(118, 100)
    assert log_bounds(ratio_hi)[1]+F(1, 2**29-1) < F(120, 100)

    e1, e2 = F(1, 2**147), F(1, 2**51)
    pair_error = F(1, 2**114)
    assert (29-400+128+96, 29-400+128+192, 1+96+29-368+128) == (-147, -51, -114)
    joint_error = 2 * (width-1) * (high*e1/width + pair_error)
    assert 2*width * (6*(e1+joint_error)+e2) / 12 < F(1, 2**28)
    numerator = 6*F(118, 100)*(low-2*high**2) - F(120, 100)**2*high
    prime_bound = F(width-1, width) * numerator / 6 - F(1, 2**28)
    extra = high * F(h-28, (h-220)*2**25) + width*(e1+F(1, 2**96)+F(1, 2**272))
    assert prime_bound > F(760654, 10**7) and extra < F(1, 10**8)
    assert prime_bound - 2*extra > F(76, 1000)
    assert 2*(high+width*e1+extra) < F(564, 1000)
    print("prime distance", float(prime_bound), "extra/context", float(extra))


def labels():
    limit = 127 + 480*(63+3*24)
    prime = bytearray([1])*(limit+1)
    prime[:2] = bytes(2)
    for p in range(2, isqrt(limit)+1):
        if prime[p]:
            prime[p*p::p] = bytes((limit-p*p)//p+1)
    parity = bytearray(limit+1)
    for x in range(1, isqrt(limit//4)+1):
        for y in range(1, isqrt((limit-4*x*x)//3)+1):
            parity[4*x*x+3*y*y] ^= 1
    values = range(127, limit+1, 480)
    assert all(not prime[n] or parity[n] for n in values)
    assert any(not prime[n] and parity[n] for n in values)
    return [prime[n] for n in values], [parity[n] for n in values]


def interval(bits, top, bottom, value):
    length = 2**(bits-top-bottom)
    step = 2**bottom
    first = (value//step)*step*length + value%step
    return range(first, first+step*length, step)


def clip(anchors, slopes, z, i):
    """Return the exact slope progression for a=z-i*slope in anchors."""
    if i == 0:
        return slopes if z in anchors else range(0)
    lo = max(slopes[0], (z-anchors[-1]+i-1)//i)
    hi = min(slopes[-1], (z-anchors[0])//i)
    difference = z-anchors[0]-i*slopes[0]
    common = gcd(i*slopes.step, anchors.step)
    if difference % common:
        return range(0)
    modulus = anchors.step//common
    phase = (difference//common) * pow(i*slopes.step//common, -1, modulus) % modulus
    start = slopes[0]+phase*slopes.step
    gap = modulus*slopes.step
    return range(lo+(start-lo) % gap, hi+1, gap)


def toy():
    prime, parity = labels()
    slots = range(4)
    stats = Counter()
    witnesses = (7, 11, 13, 17, 19, 23, 29, 31)
    small_count = [sum((127+480*z) % r == 0 for r in witnesses) for z in range(len(prime))]
    for d, y in product(range(33), repeat=2):
        assert 12*(d > 0 and y == 0) >= 6*d*(1-y)-d*(d-1)

    for at, ab, bt, bb in product(range(4), repeat=4):
        if at+ab+bt+bb != 3:
            continue
        contexts = []
        for c, t in product(range(2**(at+ab)), range(2**(bt+bb))):
            anchors = interval(6, at, ab, c)
            offsets = interval(4, bt, bb, t)
            slopes = range(9+offsets.start, 9+offsets.stop, offsets.step)
            rows = []
            for a, b in product(anchors, slopes):
                indices = tuple(a+i*b for i in slots)
                count = sum(prime[z] for z in indices)
                bit = sum(parity[z] for z in indices) % 2
                rows.append((indices, count, bit))
            contexts.append((anchors, slopes, rows))
        for (anchors, slopes, rows), (other_a, other_b, other) in combinations(contexts, 2):
            stats["contexts"] += 1
            shifts = [other_a[0]-anchors[0]+i*(other_b[0]-slopes[0]) for i in slots]
            assert shifts.count(0) <= 1
            stats["zero shifts"] += shifts.count(0)
            direct = [0]*4
            for (src, n, bit), (dst, m, other_bit) in zip(rows, other, strict=True):
                assert all(dst[i]-src[i] == shifts[i] for i in slots)
                stats["completions"] += 1
                stats["different"] += bit != other_bit
                stats["false parity"] += bit != n%2
                total = 0
                for i in slots:
                    x, y = src[i], dst[i]
                    if not shifts[i]:
                        continue
                    if prime[x] or prime[y]:
                        d = small_count[y] if prime[x] else small_count[x]
                        rest = n+m-prime[x]-prime[y]
                        total += 6*d*(1-rest)-d*(d-1)
                        if prime[x]:
                            direct[i] += d*rest
                assert total <= 12*((n-m) % 2)
            for i in slots:
                if not shifts[i]:
                    continue
                grouped = 0
                for z in range(anchors[0]+i*slopes[0], anchors[-1]+i*slopes[-1]+1):
                    if not prime[z] or not small_count[z+shifts[i]]:
                        continue
                    valid = clip(anchors, slopes, z, i)
                    assert list(valid) == [b for b in slopes if z-i*b in anchors]
                    stats["clipped"] += 1
                    stats["lost by omission"] += len(slopes)-len(valid)
                    for b in valid:
                        rest = sum(prime[z+(j-i)*b]+prime[z+(j-i)*b+shifts[j]]
                                   for j in slots if i != j)
                        grouped += small_count[z+shifts[i]]*rest
                assert direct[i] == grouped
                stats["groups"] += 1
    assert stats["false parity"] > 0 and stats["lost by omission"] > 0
    print(dict(stats))


if __name__ == "__main__":
    margins()
    toy()
