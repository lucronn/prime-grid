"""Two-sided tree join and exact integer controls for a single signed color."""

from collections import Counter, defaultdict
from itertools import combinations, product
from math import isqrt, prod
from time import process_time

from flint import fmpz

ROOT = (2, 3, 1)
SIGNS = (1, -1)


def advance(state, word):
    a, b, c = state
    for sign in word:
        a, b, c = 2*b, 3*c+sign*a, c-sign*a
    return a, b, c


def backward(word):
    a, b, c = word[-1], 1, 0
    for sign in reversed(word[:-1]):
        a, b, c = sign*(b-c), 2*a, 3*b+c
    return a, b, c


def dot(row, column):
    return row[0]*column[0]+row[1]*column[1]+row[2]*column[2]


def common(left, right):
    return next(i for i, (x, y) in enumerate(zip(left, right)) if x != y)


def determinants(a, m, b):
    left = list(product(SIGNS, repeat=a))
    right = list(product(SIGNS, repeat=b))
    rows = [backward(y) for y in right]
    first = [(i, j, common(x[::-1], y[::-1]))
             for (i, x), (j, y) in combinations(enumerate(left), 2)]
    last = [(i, j, common(x, y))
            for (i, x), (j, y) in combinations(enumerate(right), 2)]
    checks = 0
    for middle in product(SIGNS, repeat=m):
        grid = [[dot(row, advance(ROOT, x+middle)) for row in rows] for x in left]
        for i, j, t in first:
            for p, q, u in last:
                value = grid[i][p]*grid[j][q]-grid[i][q]*grid[j][p]
                assert value & -value == 1 << (m+t+u+4)
                checks += 1
    print("Dimensions, determinant checks", a, m, b, checks)


def direct(k, lag, w):
    center = 1 << (2*k+3)
    limit = isqrt(center-1)
    step = 9 << (k-lag-1)
    labels = {}
    counts = Counter()
    stats = Counter()
    for j in range(-((limit+w)//step), (limit-w)//step+1):
        x = w+j*step
        n = center-x*x
        assert x % 36 == 1 and n % 24 == 7
        factors = [(int(p), e) for p, e in fmpz(n).factor()]
        assert prod(p**e for p, e in factors) == n
        reps = 1
        for p, e in factors:
            if p % 24 in (1, 5, 7, 11):
                reps *= e+1
            elif e % 2:
                reps = 0
        ordinary = prod(e+1 for _, e in factors) % 4 == 2
        assert reps % 2 == 0 and (reps//2) % 2 == ordinary
        if reps:
            counts[x] = reps//2
        labels[x] = (j, ordinary)
        prime = len(factors) == 1 and factors[0][1] == 1
        assert not prime or ordinary
        stats["marks"] += ordinary
        stats["false"] += ordinary and not prime
        stats["negative"] += x < 0
    return labels, counts, stats


def simple_count(k, labels, counts):
    # A plain enumeration at the first two heights, timed separately.
    for x in labels:
        n = (1 << (2*k+3))-x*x
        actual = sum(isqrt(n-6*z*z)**2 == n-6*z*z for z in range(1, isqrt(n//6)+1, 2))
        assert actual == counts[x]


def join(k, lag, w, middle_length):
    a = (k-middle_length)//2
    b = k-middle_length-a
    prefixes = [advance(ROOT, x) for x in product(SIGNS, repeat=a)]
    suffixes = [backward(y) for y in product(SIGNS, repeat=b)]
    assert len(set(prefixes)) == 1 << a and len(set(suffixes)) == 1 << b
    exp = k-lag-1
    assert exp >= middle_length+4
    cut = 1 << (middle_length+4)
    modulus = 9 << exp
    orientation = -1 if k % 2 == 0 else 1
    target = orientation*w
    paths = Counter()
    stats = Counter()
    for middle in product(SIGNS, repeat=middle_length):
        buckets = defaultdict(list)
        columns = [advance(v, middle) for v in prefixes]
        for column in columns:
            value = dot(suffixes[0], column)
            buckets[value % cut].append((value, column))
        base = dot(suffixes[0], columns[0])
        row_keys = Counter()
        for row in suffixes:
            edge = dot(row, columns[0])
            wanted = target*base*pow(edge, -1, cut) % cut
            row_keys[wanted] += 1
            for value, column in buckets.get(wanted, ()):
                stats["joined"] += 1
                signed = dot(row, column)
                assert (signed-target) % cut == 0
                if (signed-target) % (1 << exp) == 0:
                    stats["dyadic"] += 1
                if (signed-target) % modulus:
                    continue
                paths[orientation*signed] += 1
                stats["lost with extra bit"] += (value*edge-signed*base) % (2*cut) != 0
        stats["left squares"] += sum(len(bucket)**2 for bucket in buckets.values())
        stats["right squares"] += sum(v*v for v in row_keys.values())
    for length, side in ((a, "left"), (b, "right")):
        bound = (1 << (length+middle_length))+length*(1 << (2*length-1))
        assert stats[side+" squares"] <= bound
    assert stats["joined"]**2 <= stats["left squares"]*stats["right squares"]
    return paths, stats, (a, middle_length, b)


def compare(k, lag):
    w = 1+(9 << (k-lag-5))
    begin = process_time()
    labels, expected, stats = direct(k, lag, w)
    direct_time = process_time()-begin
    if k <= 15:
        simple_count(k, labels, expected)
    begin = process_time()
    paths, work, lengths = join(k, lag, w, k//3)
    elapsed = process_time()-begin
    assert paths == expected
    bins = 0
    for depth in range((len(labels)-1).bit_length()+1):
        check = Counter()
        actual = Counter()
        for x, (j, bit) in labels.items():
            check[j % (1 << depth)] += bit
            actual[j % (1 << depth)] += paths[x]
        assert all((actual[j]-check[j]) % 2 == 0 for j in check)
        bins += len(check)
    print("k, lag, split, cells, labels, paths, occupied", k, lag, lengths, bins,
          len(labels), sum(paths.values()), len(paths), dict(stats))
    print("Join totals and CPU, direct CPU", dict(work), elapsed, direct_time)
    return stats+work


if __name__ == "__main__":
    for dims in ((2, 0, 1), (3, 0, 3), (3, 1, 4), (4, 2, 4)):
        determinants(*dims)
    total = Counter()
    for case in ((12, 3), (15, 4), (18, 5), (21, 6), (24, 6)):
        total.update(compare(*case))
    print("Totals", dict(total))
    assert total["false"] and total["lost with extra bit"]
