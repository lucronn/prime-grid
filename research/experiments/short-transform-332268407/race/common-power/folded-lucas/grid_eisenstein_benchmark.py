"""End-to-end arithmetic comparison of ordinary, grouped and individual selectors."""
from itertools import combinations
from math import gcd, lcm, prod
from statistics import median
from time import process_time_ns

from flint import ctx, fmpz
from gmpy2 import mpz, powmod

from grid_eisenstein_monomial import four
from grid_eisenstein_slice import prime_range
from grid_eisenstein_prune import selector


def full_power(rows, t, a_lcm):
    modulus = prod(n for _, n in rows)
    y = powmod(2, t*a_lcm*a_lcm//3, modulus)
    return selector(y, modulus)


def signed_groups(rows, t, a_lcm):
    groups = {}
    for a, n in rows:
        side = 0 if n % 8 in (1, 7) else 1
        groups.setdefault(a, [mpz(1), mpz(1)])[side] *= n
    blocks = [(a, left, right, left*right) for a, (left, right) in groups.items()]
    modulus = prod(group for _, _, _, group in blocks)
    x = powmod(2, t//6, modulus)
    hits = mpz(1)
    for a, left, right, group in blocks:
        root = powmod(x % group, a*a, group)
        hits *= selector(root, left)*selector(-root, right)
    return hits


def separate(rows, t, a_lcm):
    hits = mpz(1)
    for _, n in rows:
        y = powmod(2, (n-1)//6, n)
        if n % 8 not in (1, 7):
            y = -y
        if (y*y+y+1) % n == 0:
            hits *= n
    return hits


def certify(n, known, bound):
    """Independent Pocklington check with the smooth part of n-1."""
    assert known**2 > n and (n-1) % known == 0
    for p in prime_range(2, bound):
        if known % p:
            continue
        assert fmpz(p).is_prime()
        while known % p == 0:
            known //= p
        for base in range(2, 128):
            x = powmod(base, (n-1)//p, n)
            if gcd(x-1, n) == 1 and powmod(x, p, n) == 1:
                break
        else:
            raise AssertionError(f"Missing certificate for {p}")
    assert known == 1


def benchmark(split, m, repeats):
    pts = [pt for r, s in combinations(split, 2) for pt in four(r, s)]
    a_lcm = lcm(*(n for n in range(5, 2*max(split)+1) if gcd(n, 6) == 1))
    assert all(a_lcm % a == a_lcm % d == 0 for a, _, d in pts)
    u = mpz(3)**m
    assert u > 4*a_lcm**4+1
    z = u*a_lcm*a_lcm
    t = z*(z+1)
    rows = [(a, 1+t*a*a//d) for a, _, d in pts]
    # A base-two Fermat failure certifies a composite. Prove any survivors separately.
    expected = mpz(1)
    for (a, _, d), (_, n) in zip(pts, rows):
        if powmod(2, n-1, n) == 1:
            certify(n, z*a*a//d, 2*max(split))
            expected *= n
    assert sum(expected % n == 0 for _, n in rows) == 1
    methods = (full_power, signed_groups, separate)
    timings = [[] for _ in methods]
    for run in range(repeats):
        for j in range(3):
            i = (run+j) % 3
            start = process_time_ns()
            result = methods[i](rows, t, a_lcm)
            timings[i].append((process_time_ns()-start)/1e6)
            assert result == expected
    times = [median(values) for values in timings]
    print("Rows, groups, m, largest bits, hits", len(pts), len(set(a for a, _ in rows)), m,
          max(n.bit_length() for _, n in rows), sum(expected % n == 0 for _, n in rows))
    print("Full, grouped, separate ms, full/grouped, full/separate",
          *(round(x, 5) for x in times), round(times[0]/times[1], 3), round(times[0]/times[2], 3))


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start = process_time_ns()
    for split, m, repeats in [
        ([7, 13], 80, 45), ([7, 13], 223, 21), ([7, 13], 739, 9),
        ([7, 13, 19], 112, 15), ([7, 13, 19], 357, 9),
        ([7, 13, 19, 31], 203, 9), ([7, 13, 19, 31, 37], 251, 6),
    ]:
        benchmark(split, m, repeats)
    print("CPU seconds", (process_time_ns()-start)/1e9)


if __name__ == "__main__":
    main()
