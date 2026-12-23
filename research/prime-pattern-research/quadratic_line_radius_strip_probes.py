"""Individual probes versus aggregate accuracy with hidden affine inputs."""

from collections import Counter
from fractions import Fraction as F
from functools import reduce
from math import comb
from operator import xor

from quadratic_line_radius_strip_reflect import ALPHA


W = 1 << 23
LOW = F(".87")*(1-F(1, 2**27))/W-F(1, 2**100)
NOISE = F(".0004")/W+F(1, 2**45)
ERROR = F(".00641966")
LENGTHS = (1 << 20, 1 << 21, 1 << 22)


def h(n, p):
    return n*p-comb(n, 2)*p*p


def prices(n, error, calls=1):
    def limit(p):
        assert (n+1)*p < 1
        left, right = 0, n
        while right-left > 1:
            middle = (left+right)//2
            if h(n, p)-h(middle, p) > error:
                left = middle
            else:
                right = middle
        assert h(n, p)-h(right, p) <= error < h(n, p)-h(left, p)
        actual = (h(n, p)-error)/p
        return right, actual

    endpoints = [limit(p) for p in (LOW, LOW+NOISE)]
    zero_path, actual = map(min, zip(*endpoints))
    assert h(n, LOW)-n*(LOW+NOISE)/10 > error
    print("Length, zero-path cap, mean reads, fraction, seconds per mean read",
          n, zero_path, float(actual), float(actual/n), float(F(6127209*calls)/actual))
    return actual


def projection(n):
    # At least one binary projection has weight >= n/2 by averaging.
    bound = n//2-ERROR/(LOW*(1-(n-1)*(LOW+NOISE)))
    mean = bound*(1-F(n-1, 2)*(LOW+NOISE))
    assert mean > n/10
    print("Half-weight projection zero-path and mean fractions", float(bound/n), float(mean/n))


def pair_law(n, stats):
    p = F(1, 3*n)
    # Construct the matching zero, one, two law by its individual atoms.
    mass = {1 << i: p-(n-1)*p*p for i in range(n)}
    for i in range(n):
        for j in range(i):
            mass[(1 << i)+(1 << j)] = p*p
    mass[0] = 1-sum(mass.values())
    assert min(mass.values()) >= 0
    for m in range(n+1):
        queried = (1 << m)-1
        missed = sum(prob for mask, prob in mass.items() if mask and not mask & queried)
        assert missed == h(n, p)-h(m, p)
        early = sum(prob*min(m, (mask & -mask).bit_length() if mask else n)
                    for mask, prob in mass.items())
        assert early >= h(m, p)/p+comb(max(0, m-1), 2)*p*p
        assert (early == h(m, p)/p) == (m <= 2)
        stats["matching laws and depths"] += 1


def test_mask(law, q, count, mask, stats):
    # Units are counts among q^2 draws. Higher-order dependencies are preserved.
    m = mask.bit_count()
    unseen = 4-m
    zero = Counter({k: v for k, v in law.items() if not k & mask})
    words = {k: reduce(xor, (ALPHA[j] for j in range(4) if k >> j & 1), 0) for k in law}
    outcomes = Counter()
    early = predicted_errors = 0
    for k, freq in law.items():
        if not k & mask:
            outcomes[words[k]] += freq
        visited = k & mask
        if visited:
            first = visited & -visited
            guess = ALPHA[first.bit_length()-1]
            early += (mask & (2*first-1)).bit_count()*freq
        else:
            guess = 0
            early += m*freq
        predicted_errors += (guess != words[k])*freq
    best = sum(outcomes.values())-max(outcomes.values())
    lower = unseen*count*q-(comb(unseen, 2)+m*unseen)*count**2
    assert best >= lower
    assert early >= m*q*q-comb(m, 2)*count*q+comb(max(0, m-1), 2)*count**2
    assert predicted_errors*q+count*early >= (4*count*q-6*count**2)*q
    stats["zero path and early stop"] += 1
    for bit in range(1, 16):
        active = sum(1 << i for i in range(4) if (bit & ALPHA[i]).bit_count() % 2)
        r = (active & ~mask).bit_count()
        if r and (mask & ~active):
            stats["inactive probes"] += 1
        ones = sum(v for k, v in zero.items() if (k & active).bit_count() % 2)
        assert min(ones, sum(zero.values())-ones) >= r*count*(q-3*count)
        stats["bit predictions"] += 1


def affine(stats):
    for q in (7, 11, 17, 19):
        for pair in range(-1, q//2):
            count = 0 if pair < 0 else 2
            if 8*count > q:
                continue
            marked = {pair, q-1-pair} if count else set()
            law = Counter(sum(1 << i for i in range(4) if (a+i*b) % q in marked)
                          for a in range(q) for b in range(q))
            assert sum(law.values()) == q*q
            stats["actual affine draws"] += q*q
            for mask in range(16):
                test_mask(law, q, count, mask, stats)


if __name__ == "__main__":
    assert 3*ERROR < F(".019258995153")
    for size in LENGTHS:
        projection(size)
    reads = sum(prices(n, ERROR) for n in LENGTHS)
    print("Sum, fraction and pooled seconds per mean read",
          float(reads), float(reads/sum(LENGTHS)), float(3*6127209/reads))
    joint = prices(sum(LENGTHS), 3*ERROR, calls=3)
    for budget in (3*ERROR, 9*ERROR):
        combined = min((sum(h(n, p) for n in LENGTHS)-budget)/p
                       for p in (LOW, LOW+NOISE))
        assert combined > joint
        print("Sum of marginal errors, mean reads, fraction",
              float(budget), float(combined), float(combined/sum(LENGTHS)))
    assert 10*joint > sum(LENGTHS)
    assert h(LENGTHS[-1], F("8.67e-7")) < 0
    checks = Counter()
    affine(checks)
    for size in range(2, 9):
        pair_law(size, checks)
    print(dict(checks))
