"""Produce a quadratic score at a binomial argument using only prime sums."""
from math import comb, isqrt, lcm
from statistics import median
from time import process_time

from flint import ctx, fmpz


def factorial_score(n):
    """Sum (p−1)^2 v_p(n!) via the prime count and first two prime moments."""
    if n < 2:
        return 0
    root = isqrt(n)
    # Exactly the distinct positive floor quotients n//k, in descending order.
    values = [n//i for i in range(1, n//(root+1)+1)]
    values.extend(range(root, 0, -1))
    moments = {v: (v-1, v*(v+1)//2-1, v*(v+1)*(2*v+1)//6-1) for v in values}
    score = 0
    for p in range(2, root+1):
        count, first, second = moments[p-1]
        if count == moments[p][0]:
            continue
        # Include every power of this small prime.
        multiple = n//p
        while multiple:
            score += (p-1)**2 * multiple
            multiple //= p
        for v in values:
            if v < p*p:
                break
            c, s, t = moments[v]
            a, b, e = moments[v//p]
            moments[v] = (c - (a-count), s - p*(b-first), t - p*p*(e-second))

    def weighted(v):
        count, first, second = moments[v]
        return second-2*first+count

    # For p>root there is only the first power, once per multiplier j<=n/p.
    baseline = weighted(root)
    for j in range(1, n//(root+1)+1):
        score += weighted(n//j)-baseline
    return score


def locate(center, size):
    """Search the first positive prefix on a row satisfying the leakage bound."""
    zero = factorial_score(center)
    scale = (center//size)**2
    queries = 0

    def positive(j):
        nonlocal queries
        queries += 1
        difference = factorial_score(center+j)-zero-factorial_score(j)
        return 64*difference >= 61*scale

    if not positive(size):
        return None, queries
    low, high = 0, size
    while high-low > 1:
        mid = (low+high)//2
        if positive(mid):
            high = mid
        else:
            low = mid
    return high, queries


def check():
    # Independent tiny reference with exact binomial coefficients.
    def additive(x):
        return sum(e*(int(p)-1)**2 for p, e in fmpz(x).factor())

    values = [factorial_score(n) for n in range(513)]
    assert values[0] == 0
    for n in range(1, 513):
        assert values[n]-values[n-1] == additive(n)
    for n in range(1, 96):
        for j in range(n+1):
            assert values[n]-values[n-j]-values[j] == additive(comb(n, j))
    print("Factorial differences and binomial scores", 512, sum(range(2, 97)))


def small_rows():
    for size in (4, 8):
        multiple = lcm(*range(1, size+1))
        for j in range(1, 7):
            center = multiple << (multiple.bit_length()+j)
            labels = [1+center//d for d in range(1, size+1)]
            # Verify the leakage margin separately for these reduced rows.
            primes = [i for i, n in enumerate(labels, 1) if fmpz(n).is_prime()]
            other = sum(e*(int(p)-1)**2 for n in labels if not fmpz(n).is_prime()
                        for p, e in fmpz(n).factor())
            assert 64*other < 61*(center//size)**2
            start = process_time()
            result, calls = locate(center, size)
            grouped = process_time()-start
            assert result == (min(primes) if primes else None)
            times = []
            for _ in range(5):
                start = process_time()
                for _ in range(256):
                    direct = next((d for d, n in enumerate(labels, 1) if fmpz(n).is_prime()), None)
                times.append((process_time()-start)/256)
                assert direct == result
            print("T, B, first d, calls, grouped ms, direct ms",
                  center, size, result, calls, 1000*grouped, 1000*median(times))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use assertions for verification")
    ctx.threads = 1
    check()
    small_rows()
