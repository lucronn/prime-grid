"""Combined conductor ceiling for low-degree cyclotomic norm witnesses."""

from itertools import product
from math import gcd, isqrt, lcm, prod
from time import process_time

from flint import arb, ctx, fmpz_poly

from construction_variable import prime_table, small_product
from principal_norm import PRIZE_BITS, conductor_bound


SPLIT = 69_200_000
HEIGHT = 28
PHI_CAP = 2_699_784_126
T = fmpz_poly([0, 1])


def box_counts(h):
    """Integer coefficient boxes cut by necessary signs at the two radii."""
    lines = h * (h-1) // 2
    quadratics = cubics = 0
    for a in range(1, h):
        for c in range(-a, a+1):
            if c == 0:
                continue
            for b in range(2*h):
                if h*h - b*h + a*c > 0 and a+c != b and a+c != -b:
                    quadratics += 1

        for b in range(1-3*h, 3*h):
            for c in range(1-3*h, 3*h):
                if a == 1 and b > c:
                    continue
                if abs(b*h*h + a*a) >= h**3 + a*c*h:
                    continue
                if abs(c*h*h + a) >= h**3 + b*h:
                    continue
                if a+b+c+1 == 0 or -a+b-c+1 == 0:
                    continue
                cubics += 1
    return lines, quadratics, cubics


def interval_counts(h):
    """Recount the final coefficient by exact endpoints instead of scanning it."""
    lines = quadratics = cubics = 0
    for a in range(1, h):
        lines += a
        for c in range(-a, a+1):
            if c:
                top = min(2*h-1, (h*h+a*c-1)//h)
                quadratics += top+1 - int(abs(a+c) <= top)
        for b in range(1-3*h, 3*h):
            low = max(
                b if a == 1 else 1-3*h,
                1 + (abs(b*h*h+a*a) - h**3)//(a*h),
                1 + (-h**3-b*h-a)//(h*h),
            )
            high = min(3*h-1, (h**3+b*h-a-1)//(h*h))
            if low <= high:
                excluded = {-a-b-1, -a+b+1}
                cubics += high-low+1 - sum(low <= c <= high for c in excluded)
    return lines, quadratics, cubics


def check_ceiling():
    conductor_bound()
    assert PRIZE_BITS == 332_200_000
    assert (SPLIT-1)**2 > PHI_CAP
    assert PHI_CAP // SPLIT == 39
    assert prod(p-1 for p in (2, 3, 5, 7, 11)) > 39
    assert 52_000 * 51_999 > PHI_CAP
    assert PHI_CAP+1 < 2**32
    assert (SPLIT-96)*arb(HEIGHT).log() > (PRIZE_BITS+192)*arb(2).log()

    for h in (2, 3, 5, 9, HEIGHT):
        counts = box_counts(h)
        assert counts == interval_counts(h)
    assert counts == (378, 20_765, 80_136)
    large = sum(d*count for d, count in enumerate(counts, 1))
    assert large == 282_316
    small = small_product(SPLIT)
    extra = prime_table(52_000)[0][52_000]
    assert 99_934_731 < small < 99_934_732 and extra == 5_319
    total = small + 32*(large+extra)
    assert 109_139_051 < total < 109_139_052
    threshold = 99_999_999*arb(10).log()/arb(2).log()
    assert 3*109_139_052 < threshold and PRIZE_BITS < 2*threshold
    print("Boxes, large-prime count", counts, large)
    print("Small-prime bits, higher-power count, combined bits",
          float(small), extra, float(total))


def norm(m, f):
    return abs(int(fmpz_poly.cyclotomic(m).resultant(f)))


def common_prime():
    f = 4*T**2 + 3*T + 2
    g = T**3 + 3*T**2 + 2
    a, b = norm(9, f), norm(11, g)
    n = gcd(a, b)
    assert (a, b, n) == (8_913, 68_333, 2_971)
    assert 11**3 < n < lcm(9, 11)**2 and gcd(n, 99) == 1
    for m, polynomial, x in ((9, f, 858), (11, g, 2884)):
        assert polynomial(x) % n == fmpz_poly.cyclotomic(m)(x) % n == 0
        assert pow(x, m, n) == 1
        assert gcd(pow(x, 3 if m == 9 else 1, n)-1, n) == 1
    assert all(n % d for d in range(2, isqrt(n)+1))
    print("Norms and common prime", a, b, n)


def totient(m):
    return sum(gcd(i, m) == 1 for i in range(1, m+1))


def sparse_checks():
    # Direct resultants on the shifted polynomial versus the smaller index.
    # Independently enumerate roots at small primes occurring just once.
    primes = [p for p in range(2, 101)
              if all(p % d for d in range(2, isqrt(p)+1))]
    shapes = ([2, -1], [2, 3, 4], [2, 0, 3, 1], [1, -1, 0, 1])
    checked = singles = folded = repeated = 0
    for m, j, coeff in product(range(3, 32), (1, 2, 3, 5, 6, 7), shapes):
        h = m//gcd(m, j)
        degree = totient(m)//totient(h)
        sparse = sum(a*T**((2+i*j) % m) for i, a in enumerate(coeff))
        n = norm(m, sparse)
        assert n == norm(h, fmpz_poly(coeff))**degree
        checked += 1
        for q in primes:
            if not n or m % q == 0 or n % q:
                continue
            if n % (q*q) == 0:
                repeated += 1
                continue
            assert degree == 1 and (h == m or (m == 2*h and h % 2))
            assert (q-1) % m == 0
            # Successive powers give the exact order independently of Φ_m.
            roots = []
            for x in range(1, q):
                if sparse(x) % q:
                    continue
                order = next(t for t in range(1, q) if pow(x, t, q) == 1)
                if order == m:
                    roots.append(x)
            assert len(roots) == 1
            assert fmpz_poly(coeff)(pow(roots[0], j, q)) % q == 0
            singles += 1
            folded += h != m
    assert norm(3, T**2+8*T+1) == norm(12, T**2-3) == 7**2
    assert singles and folded and repeated
    print("Sparse norms, unique roots, halved indices, repeated incidences",
          checked, singles, folded, repeated)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    start = process_time()
    ctx.prec = 144
    check_ceiling()
    common_prime()
    sparse_checks()
    print("CPU seconds", round(process_time()-start, 3))
