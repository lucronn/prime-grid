"""Variable-exponent order bounds and small exact common-factor extractions."""

from itertools import combinations
from math import gcd, isqrt, lcm, prod
from time import process_time

from flint import arb, ctx, fmpz, fmpz_mat, fmpz_poly


def prime_table(n):
    """Prime counts and sums for every distinct floor(n/k)."""
    values = [n//k for k in range(1, isqrt(n)+1)]
    values.extend(range(values[-1]-1, 0, -1))
    counts = {x: x-1 for x in values}
    sums = {x: x*(x+1)//2-1 for x in values}
    for p in range(2, isqrt(n)+1):
        if counts[p] == counts[p-1]:
            continue
        count, total = counts[p-1], sums[p-1]
        for x in values:
            if x < p*p:
                break
            y = x//p
            counts[x] -= counts[y]-count
            sums[x] -= p*(sums[y]-total)
    return counts, sums


def small_product(bound):
    """AM-GM on dyadic blocks, using exact counts and sums."""
    counts, sums = prime_table(bound)
    upper = arb(0)
    x = bound
    while x > 1:
        y = x//2
        count = counts[x]-counts[y]
        if count:
            mean = arb(sums[x]-sums[y])/count
            upper += count*mean.log()/arb(2).log()
        x = y
    return upper


def check_bounds():
    assert prime_table(65_536)[0][65_536] == 6542
    assert prime_table(80_000)[0][80_000] == 7837
    rows = (
        (332_200_000, 17_000_000, 800_000, 26_631_008, 12),
        (500_000_000, 24_500_000, 1_500_000, 38_867_764, 8),
        (1_110_000_000, 52_000_000, 2_700_000, 80_894_153, 4),
        (1_550_000_000, 71_500_000, 3_400_000, 110_367_805, 3),
    )
    for bits, x, height, ceiling, power in rows:
        assert 4*bits < 80_000**2 < 2**33 and x*x > 2*bits
        assert height < 2**22 and (x-1)*arb(height).log() > (bits+1)*arb(2).log()
        assert 2*(bits+45)**2 < 2**64
        theta = small_product(x)
        rank = prime_table(height)[0][height]
        upper = theta + 8000*33 + 28*rank + 4*6542
        assert ceiling-1 < upper < ceiling
        assert power*ceiling*arb(2).log() < 99_999_999*arb(10).log()
        print("Bit cap, X, height cap, rank, small-product bits, LCM bits",
              bits, x, height, rank, float(theta), ceiling)
    assert 5*(136_279_841-1) > 2*rows[0][0]
    possible = [m for m in range(1, 33) if fmpz(m).euler_phi() <= 4]
    assert lcm(*possible) == 120


def check_prime_tables():
    primes = [p for p in range(2, 5001) if all(p % i for i in range(2, isqrt(p)+1))]
    checked = 0
    for n in (2, 3, 8, 9, 10, 137, 2017, 5000):
        counts, sums = prime_table(n)
        for x in counts:
            small = [p for p in primes if p <= x]
            assert counts[x] == len(small) and sums[x] == sum(small)
            checked += 1
        assert arb(prod(p for p in primes if p <= n)).log()/arb(2).log() < small_product(n) + arb("1e-20")
    print("Exact count and sum pairs", checked)


def homogeneous(m, a, b):
    f = fmpz_poly.cyclotomic(m)
    return sum(int(c)*a**i*b**(f.degree()-i) for i, c in enumerate(f.coeffs()))


def order(a, b, q):
    value = a*pow(b, -1, q) % q
    return next(i for i in range(1, q) if pow(value, i, q) == 1)


def cyclotomic_checks():
    tests = proper = ramified = 0
    for a in range(2, 9):
        for b in range(1-a, a):
            if gcd(a, b) != 1:
                continue
            values = {m: homogeneous(m, a, b) for m in range(1, 25)}
            for m, value in values.items():
                assert prod(values[j] for j in range(1, m+1) if m % j == 0) == a**m-b**m
                if m <= 2:
                    continue
                assert value**2 >= a**int(fmpz(m).euler_phi())
                for p, e in fmpz(m).factor():
                    p = int(p)
                    if e == 1 and p >= 3:
                        degree = int(fmpz(m//p).euler_phi())
                        assert 2**degree * value > a**((p-2)*degree)
                for prime, _ in fmpz(value).factor():
                    q = int(prime)
                    r = order(a, b, q) if q < 1024 else next(
                        i for i in range(1, m+1) if pow(a, i, q) == pow(b, i, q))
                    assert m % r == 0 and (m % q == 0 or r == m)
                    tests += 1
                    proper += q < value
                    ramified += m % q == 0
    print("Order checks, proper factors, ramified factors", tests, proper, ramified)
    left, right = homogeneous(14, 25, -1), homogeneous(15, 8, 3)
    candidate = gcd(left, right)
    assert candidate == 19_531 and left == 13_021*candidate and right == 571*candidate
    assert gcd(candidate, 210) == 1 and 15**3 < candidate < 210**2
    assert all(candidate % i for i in range(2, isqrt(candidate)+1))
    print("Common prime and input values", candidate, left, right)


def valuations(n):
    row = []
    for p in (2, 3, 5, 7):
        e = 0
        while n % p == 0:
            n //= p
            e += 1
        row.append(e)
    assert n == 1
    return row


def rank_checks():
    # Keep an arbitrary independent subset, then test the missing-order
    # divisibility using the first nonzero maximal minor.
    pairs = [(a, b) for a in range(9, 1, -1) for b in range(1, a) if gcd(a, b) == 1]
    checked = increases = 0
    for q in range(11, 258):
        if not fmpz(q).is_prime():
            continue
        for size in (4, 8, 12, len(pairs)):
            rows = []
            selected = total = 1
            for a, b in pairs[:size]:
                row = [x-y for x, y in zip(valuations(a), valuations(b))]
                r = order(a, b, q)
                total = lcm(total, r)
                if fmpz_mat(rows+[row]).rank() > len(rows):
                    rows.append(row)
                    selected = lcm(selected, r)
            for cols in combinations(range(4), len(rows)):
                minor = int(fmpz_mat([[row[c] for c in cols] for row in rows]).det())
                if minor:
                    break
            assert minor and (abs(minor)*selected) % total == 0
            checked += 1
            increases += total > selected
    assert [order(a, b, 7) for a, b in ((4, 3), (6, 1), (2, 1))] == [2, 2, 3]
    assert fmpz_mat([[2, -1], [1, 1]]).det() == 3
    print("Independent-subset comparisons and strict increases", checked, increases)


if __name__ == "__main__":
    ctx.prec = 144
    ctx.threads = 1
    start = process_time()
    check_prime_tables()
    check_bounds()
    cyclotomic_checks()
    rank_checks()
    print("CPU seconds", process_time()-start)
