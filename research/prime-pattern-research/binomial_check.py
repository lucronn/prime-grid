"""Exhaust small Pascal rows, prime-power blocks, gaps and proposed compressions."""

from collections import Counter
from math import comb, gcd, prod

from binomial_probe import exact
from overlap_check import factor
from structure import primes_through


def roots(p, q, h):
    """Cross-multiply first. Divide the difference by q before reducing mod p."""
    values = set()
    for x in range(p):
        delta = prod(x+d-q for d in range(1, h+1))-prod(x+d for d in range(1, h+1))
        quotient, remainder = divmod(delta, q)
        assert remainder == 0
        if quotient % p == 0:
            values.add(x)
    assert len(values) < h
    return values


def blocks(n, p, power, row, stats):
    q = n//p
    local = [exact(q, j) % power for j in range(q)]
    collapsed = [exact(n//power, j) % p for j in range(n//power)]
    for r, value in enumerate(row):
        assert value % power == local[r//p]
        assert value % p == collapsed[r//power]
    stats["local blocks"] += len(row)
    window = min(p, 16)
    for h in range(1, window):
        allowed = roots(p, q, h)
        starts = [j for j in range(q-h) if local[j] == local[j+h] == 1]
        assert all(j % p in allowed for j in starts)
        stats["gap polynomials"] += 1
        stats["passing pairs"] += len(starts)
    hits = 0
    for length in range(1, n+1):
        hits += local[(length-1)//p] == 1
        # The last p-block can be partial. Use the exact ceiling for this check.
        size = (length+p-1)//p
        copies = (size+p-1)//p
        upper = 6*(window+size-1)+copies*window*(window-1)*(window-2)
        assert 6*window*hits <= p*upper
        stats["prefixes"] += 1


def localize(n, row, least, stats):
    if least == n:
        assert all(value % n == 1 for value in row)
        return
    assert all(row[r] % n == 1 for r in range(least))
    assert all(row[r] % n != 1 for r in range(least, 2*least))
    high = 1
    while row[high] % n == 1:
        high *= 2
    low = high//2
    while high-low > 1:
        mid = (low+high)//2
        if row[mid] % n == 1:
            low = mid
        else:
            high = mid
    assert high == least
    stats["first failure"] += 1
    for r in range(1, n):
        if row[r] % n == 1:
            continue
        low, high = 0, r
        while high-low > 1:
            mid = (low+high)//2
            if row[mid] % n == 1:
                low = mid
            else:
                high = mid
        assert 1 < gcd(high, n) < n
        stats["arbitrary failures"] += 1


def compressions(n, row, stats):
    assert row == row[::-1]
    half = (n-1)//2
    if n <= 63:
        coefficients = [exact(half+1, i) for i in range(half+1)]
        for r in range(n):
            assert row[r] == sum(coefficients[i]*coefficients[r-i]
                                for i in range(max(0, r-half), min(half, r)+1))
            stats["doubling"] += 1
    for j in range(n) if n <= 63 else (0, 1, 2, 8, n-2, n-1):
        error = sum((row[r]-1)*comb(r, j) for r in range(j, n))
        assert error == int(j == n-1)-comb(n, j+1)
        assert error % n == 0 or 1 < gcd(n, j+1) < n
        stats["Newton"] += 1
    if n % 24 == 7:
        check2 = pow(2, n-1, n) == 1
        check3 = pow(3, half, n) == n-1
        check4 = pow(2, half, n) == 1
        for m, expected in ((2, check2), (3, check3), (4, check4), (6, check2 and check3)):
            folded = all(sum(row[j::m]) % n == len(row[j::m]) % n for j in range(m))
            assert folded == expected
            stats["cyclic"] += 1


def pascal():
    primes = primes_through(32)
    row = [1]
    stats = Counter()
    for degree in range(1, 511):
        row = [a-b for a, b in zip(row+[0], [0]+row)]
        n = degree+1
        if n % 2 == 0:
            continue
        parts = factor(n, primes)
        stats["odd rows"] += 1
        stats["coefficients"] += len(row)
        stats["prime powers"] += len(parts) == 1 and parts[0][1] > 1
        stats["repeated"] += any(e > 1 for _, e in parts)
        for p, exponent in parts:
            blocks(n, p, p**exponent, row, stats)
        for r in range(1, n):
            assert r*(row[r]-row[r-1]) == -n*row[r-1]
        localize(n, row, parts[0][0], stats)
        compressions(n, row, stats)
    print("Pascal", dict(stats))
    n = 8911
    assert n == 7*19*67 and n % 24 == 7
    assert all((n-1) % (p-1) == 0 for p in (7, 19, 67))
    assert pow(2, n-1, n) == 1 and pow(3, (n-1)//2, n) == n-1


def random_multiplier():
    stats = Counter()
    for p, e, q in ((3, 1, 17), (5, 1, 31), (7, 1, 53), (3, 2, 13), (5, 2, 7)):
        m = p**e
        n = m*q
        for t in range(1, 2*p+1):
            for r in range(n):
                j = r//m
                value = exact(t*n, r)
                assert value % p == exact(t*q, j) % p
                assert value % m == exact(t*n//p, r//p) % m
                if value % p == 1:
                    assert all(j//base % p <= (t*q-1)//base % p for base in (1, p, p*p))
                stats["randomized coefficients"] += 1
            if t % p:
                for start in range(0, q-p+1, p):
                    hits = sum(exact(t*q, start+y) % p == 1 for y in range(p))
                    for h in range(2, p+1):
                        assert 6*h*hits <= 6*(h+p-1)+h*(h-1)*(h-2)
                        stats["complete digit windows"] += 1
        for length in (p, p*p):
            # Compare the sharp rational prefix degree formula on tiny rows.
            for t in range(1, 2*p+1):
                b = (t*n-1) % length
                assert length <= t*n
                for i in range(length):
                    assert exact(t*n, i) % p == ((-1)**i*comb(b, i)) % p
                stats["prime-power prefixes"] += 1
    print("random top and prefix", dict(stats))


if __name__ == "__main__":
    pascal()
    random_multiplier()
