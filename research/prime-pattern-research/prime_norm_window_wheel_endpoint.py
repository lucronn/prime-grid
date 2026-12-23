"""Partial Euler endpoints, exact resultant checks and supply of known signs."""

from collections import Counter
from math import gcd, isqrt, log2
from random import Random

from literal_check import determinant
from prime_norm_window_wheel_quarterroot import R, evaluate, multiply, primes_to, reduce_shifts


def product_norm(rows):
    # Pair the two roots Y,-Y over each value of Y^2. Reduce in Y^2 at each step.
    while len(rows) > 1:
        half = len(rows)//2
        out = [[0]*(2*len(rows[0])-1) for _ in range(half)]
        for i, a in enumerate(rows):
            for j in range(i % 2, len(rows), 2):
                position = (i+j)//2
                sign = -1 if i % 2 else 1
                if position >= half:
                    position -= half
                    sign = -sign
                for k, value in enumerate(multiply(a, rows[j])):
                    out[position][k] += sign*value
        rows = out
    return rows[0]


def matrix_norm(rows, t):
    # Independent determinant of multiplication in Z[Y]/(Y^A+1).
    values = [evaluate(row, t) for row in rows]
    matrix = [[values[i-j] if i >= j else -values[i-j] for j in range(len(rows))]
              for i in range(len(rows))]
    try:
        return determinant(matrix)
    except StopIteration:
        return 0


def controls():
    stats = Counter()
    rng = Random(336)
    for a in (2, 4, 8, 16):
        for u in (3, 9, 27, 51, 111, 123):
            v = isqrt(u-2)
            exceptional = v*v == u-2
            degree = a//2 if exceptional else a
            for j in range(4):
                if j == 0:
                    rows = [[0]*8 for _ in range(a)]
                    rows[0][0] = rows[0][4] = -1
                    rows[a//2][2] = v
                else:
                    rows = [[rng.randint(-3, 3) for _ in range(8)] if i < degree else [0]*8
                            for i in range(a)]
                result = product_norm(rows)
                mass = sum(abs(x) for row in rows for x in row)
                assert sum(map(abs, result)) <= mass**a
                depth = 7*a//8
                shifted = reduce_shifts(result, 4*depth, u)
                bound = mass**a*(1+u)**depth
                assert sum(map(abs, shifted)) <= bound
                assert (not any(shifted)) == (exceptional and j == 0)
                stats["formal zeros"] += not any(shifted)
                stats["resultants"] += 1
                for t in (2, 16, 127):
                    n = t**8+u*t**4+1
                    exact = matrix_norm(rows, t)
                    assert exact == evaluate(result, t)
                    assert (exact-pow(t, 4*depth, n)*evaluate(shifted, t)) % n == 0
                    stats["determinants"] += 1
                t = 1 << (bound.bit_length()+1)
                n = t**8+u*t**4+1
                assert (evaluate(result, t) % n == 0) == (not any(shifted))
                stats["certified lifts"] += 1
    n, a = 401, 4
    y = pow(3, (n-1)//(2*a), n)
    assert pow(y, a, n) == n-1 and y**a+1 > n
    print("height escape", n, y, y**a+1)
    print("norm checks", dict(stats))


def signs():
    trial = primes_to(66000)
    stats = Counter()
    for r in (8, 12, 16):
        t = 1 << (r//4)
        l = t**4
        for u in range(3, 226, 6):
            n = l*l+u*l+1
            label = all(n % p for p in trial if p*p <= n)
            stats["labels"] += 1
            stats["primes"] += label
            v = isqrt(u-2)
            exceptional = v*v == u-2
            if exceptional:
                stats["special"] += 1
                stats["special primes"] += label
            for b in (3, 6):
                mid = pow(b, (n-1)//4, n)
                for s in range(1, r):
                    a = 1 << s
                    y = pow(b, (n-1)//(2*a), n)
                    assert pow(y, a//2, n) == mid
                    assert (pow(y, a, n) == n-1) == label
                    stats["all depths"] += 1
                if not exceptional:
                    continue
                if gcd(v, n) > 1:
                    assert not label
                    stats["nonunits"] += 1
                    continue
                root = (l+1)*pow(v*t*t, -1, n) % n
                assert root**2 % n == n-1
                positive = mid == root
                negative = mid == n-root
                assert (positive or negative) == label
                stats["positive"] += positive
                stats["negative"] += negative
                stats["sign checks"] += 1
                if label:
                    print("sign", r, u, b, 1 if positive else -1)
    print("trial comparisons", dict(stats))


def quartic():
    trial = primes_to(1_100_000)
    stats = Counter()
    first = {}
    for r in (8, 12, 16, 20):
        l = 1 << r
        for v in range(1, 256, 2):
            u = v*v+2
            if v % 3 == 0 or u >= l:
                continue
            a, c = l+1, v << (r//2)
            n = a*a+c*c
            assert isqrt(n) < 1_100_000 and n == l*l+u*l+1
            label = all(n % p for p in trial if p*p <= n)
            stats["all"] += 1
            stats["prime"] += label
            if gcd(c, n) != 1:
                assert not label
                stats["nonunit"] += 1
                continue
            sigma = 1 if v % 3 == 1 else -1
            root = -a*pow(c, -1, n) % n
            if label:
                assert pow(2, (n-1)//4, n) == 1
                stats["plus" if sigma < 0 else "minus"] += 1
                first.setdefault(sigma, (r, v, n))
            for b in (3, 6):
                y = pow(b, (n-1)//4, n)
                assert (y == sigma*root % n) == label
                stats["powers"] += 1
    assert len(first) == 2
    print("quartic sign", dict(stats), first)


def supply():
    for s in range(1, 16):
        a = 1 << s
        depth = 7*a//8
        h = (R//4-1-2078*depth)//a-3-s
        assert a*(s+h+3)+2078*depth < R//4 <= a*(s+h+4)+2078*depth
        print("s, A, h", s, a, h)
    high = isqrt(6*2**2075-5)
    count = high-high//2-high//3+high//6
    assert high < 2**1039 and count < 2**1038
    print("log2 count, panel probability", log2(count), log2(count)-2048)
    for bits in (8, 12, 16):
        size = 1 << bits
        end = isqrt(6*size*2-5)
        positions = [(v*v-1)//6 for v in range(1, end+1) if gcd(v, 6) == 1]
        assert len({x % size for x in positions}) == len(positions)
        expected = [x for x in range(2*size) if isqrt(6*x+1)**2 == 6*x+1]
        assert positions == expected
        print("toy origins", bits, len(positions))
    print("saving at most one square per path, seconds", 2*.0066899224)


if __name__ == "__main__":
    controls()
    signs()
    quartic()
    supply()
