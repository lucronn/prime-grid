"""Exact binomial Jacobi sign ranks and small reciprocal screening controls."""

from collections import Counter
from itertools import combinations
from math import gcd, prod
from time import process_time

from character import jacobi
from prime_norm_window_wheel_quarterroot import primes_to


TRIAL = primes_to(32768)


def support(a, j):
    # Index the odd leaves by their representatives in [1,A), up to inversion.
    copies = j & -j
    step = 2*a//copies
    mask = 0
    for exponent in range(j//copies, 2*a, step):
        index = min(exponent, 2*a-exponent)
        mask ^= 1 << (index//2)
    return mask


def insert(pivots, mask, rhs=0):
    while mask:
        lead = mask.bit_length()-1
        if lead not in pivots:
            pivots[lead] = mask, rhs
            return True
        old, bit = pivots[lead]
        mask ^= old
        rhs ^= bit
    return not rhs


def prime_rows(a):
    rows = []
    for odd in range(1, 1 << 18, 2):
        p = 4*a*odd+1
        if p % 24 != 17 or any(p % q == 0 for q in TRIAL if q*q <= p):
            continue
        y = pow(3, 2*odd, p)
        assert pow(y, a, p) == p-1 and p < 2**30
        rows.append((p, y))
        if len(rows) == a//2+48:
            break
    assert len(rows) == a//2+48
    return rows


def ranks():
    stats = Counter()
    for s in range(3, 11):
        a = 1 << s
        d = a//4
        rows = prime_rows(a)
        columns = [0]*a
        for row, (p, y) in enumerate(rows):
            x = 1
            for j in range(1, a):
                x = x*y % p
                if j % 2 == 0 and d+1 < j < a-d-1:
                    continue
                sign = pow(1-x, (p-1)//2, p)
                assert sign in (1, p-1)
                if sign == p-1:
                    columns[j] |= 1 << row
                stats["direct signs"] += 1
                if j >= a-d-1:
                    # 1+y^(A-j) and 1-y^j have the same symbol here.
                    assert jacobi(1+pow(y, a-j, p), p) == (1 if sign == 1 else -1)
                    stats["inverse checks"] += 1
        odd_basis = {}
        for j in range(1, a, 2):
            insert(odd_basis, columns[j])
        formal, actual = {}, {}
        for j in range(1, a, 2):
            assert support(a, j) == 1 << (j//2)
        for j in range(2, a, 2):
            assert support(a, j) == support(a, j//2) ^ support(a, a-j//2)
            stats["doublings"] += 1
        for j in range(1, d+2):
            for index in (j, a-j):
                mask = support(a, index)
                signs = 0
                bits = mask
                while bits:
                    bit = bits & -bits
                    signs ^= columns[2*(bit.bit_length()-1)+1]
                    bits -= bit
                assert columns[index] == signs
                insert(formal, mask)
                insert(actual, signs)
            expected = j+(j+1)//2
            assert len(actual) == len(formal)
            if j <= d:
                assert len(formal) == expected
            else:
                assert len(formal) < expected
            stats["prefixes"] += 1
        assert len(odd_basis) == a//2
        print("s, rows, last p, odd rank, boundary rank, extra dependencies",
              s, len(rows), rows[-1][0], len(odd_basis), len(actual), expected-len(actual))
    print("rank checks", dict(stats))


def symbol(value, n, stats):
    result = jacobi(value, n)
    stats["symbols"] += 1
    if not result:
        if value % n:
            stats["proper gcd"] += 1
        else:
            stats["zero"] += 1
    return result


def fixed_test(values, n, stats):
    signs = [symbol(x, n, stats) for x in values]
    if 0 in signs:
        return any(not sign and value % n for sign, value in zip(signs, values))
    return prod(signs) == -1


def all_pairs(a, stored, n, stats):
    equations = {}
    reject = False
    for j, (lo, hi) in DIFFERENCES.items():
        for sign in (-1, 1):
            value = stored[lo]+sign*stored[hi]
            chi = symbol(value, n, stats)
            if not chi:
                reject |= bool(value % n)
                continue
            mask = support(a, j if sign == -1 else a-j)
            if not insert(equations, mask, int(chi < 0)):
                reject = True
    return reject


def compare(s, y, n, label, counts):
    a = 1 << s
    d = a//4
    stored = {0: 1, 1: y}
    j = 1
    while j < a//2:
        stored[2*j] = stored[j]**2 % n
        j *= 2
    t = stored[d]
    last = stored[a//2]
    third = t*stored[d//2] % n
    sharp = t*y % n
    assert (last*last % n == n-1) == label
    tests = {
        "final": [1-last, 1+last],
        "three": [1+t, 1-third, 1+third],
        "sharp": [1+stored[4], t-y, t+y, 1-sharp, 1+sharp],
    }
    for name, values in tests.items():
        stats = counts[name]
        rejected = fixed_test(values, n, stats)
        stats["rejected"] += bool(rejected)
        assert not (label and rejected)
    stats = counts["joint"]
    rejected = all_pairs(a, stored, n, stats)
    stats["rejected"] += rejected
    assert not (label and rejected)


S = 8
EXPONENTS = [0]+[1 << i for i in range(S)]
DIFFERENCES = {hi-lo: (lo, hi) for lo, hi in combinations(EXPONENTS, 2)}


def labels():
    wheel = prod(p for p in TRIAL if p <= 1024)
    stats = Counter()
    pool = []
    for r in range(20, 64):
        l = 1 << r
        for u in range(3, 226, 6):
            stats["raw"] += 1
            if u == 123 and r % 5 == 0:
                continue
            stats["eligible"] += 1
            n = l*l+u*l+1
            if gcd(n, wheel) > 1:
                continue
            label = pow(3, (n-1)//2, n) == n-1
            assert label == (pow(6, (n-1)//2, n) == n-1)
            stats["screened"] += 1
            stats["primes"] += label
            prefix = 2*r-1-S
            pool.append((n, label, prefix))
    print("small labels", dict(stats))
    return pool


def schedules():
    pool = labels()
    counts = {name: Counter() for name in ("final", "three", "sharp", "joint")}
    before = process_time()
    for n, label, _ in pool:
        y = pow(3, (n-1) >> (S+1), n)
        compare(S, y, n, label, counts)
    print("all controls cpu", process_time()-before, "distinct differences", len(DIFFERENCES))
    primary = sum(prefix+S for n, label, prefix in pool)
    replay = sum(prefix+S for n, label, prefix in pool if label)
    print("matched primary and all positive replays", primary, replay)
    for name, stats in counts.items():
        print(name, dict(stats))
        for cost in (1, 1.5):
            if name in ("three", "sharp"):
                saved = 2*stats["rejected"]-cost*len(pool)
            else:
                saved = stats["rejected"]
            extra = saved/stats["symbols"]
            print("multiply, saved squares, percent, speedup, break-even square units, us",
                  cost, saved, 100*saved/(primary+replay), (primary+replay)/(primary+replay-saved),
                  extra, 6689.9224*extra)


if __name__ == "__main__":
    ranks()
    schedules()
