"""Check a common baby-step / giant-step product for the Proth progression."""

from itertools import batched
from math import gcd, isqrt, log2, prod

from flint import ctx, fmpz, fmpz_mod_poly_ctx


def target_size():
    """Certify bounds by stripping the large power of two before comparisons."""
    m, v, U = 332_192_752, 5**24, 6*2**27-5
    assert m % 2 == 0 and v % 6 == U % 6 == 1
    assert (v*U).bit_length() <= m and 3*U.bit_length() < m
    # X U^3 / 2^m = v U^4 + U^3 / 2^m.
    coefficient = v*U**4
    k = (m+coefficient.bit_length()+4)//5
    assert 2**(5*(k-1)-m) < coefficient
    assert coefficient+1 <= 2**(5*k-m)
    assert k == 66_438_586
    # M = 2^k. Check B >= 4 M^2 and each upper-bound term <= 2^(m-2).
    upper_b = m+v.bit_length()
    assert U.bit_length() < k and upper_b-1 >= 2+2*k and 2*k < m
    assert 3+k+upper_b <= 2*(m-2)
    assert 3*k <= 2*m and 1+k <= m-2
    # Bound G/M with 2/3 < log(2) < 3/4.
    assert 3*2**27 < 8*(k+1)-9
    assert 4+5*(4+3*(k+1)) < 4*2**28
    print("log2 of the unrounded fifth root, approximately", (m+log2(coefficient))/5)
    print("log2 M and strict log2 giant-count bounds", k, k+27, k+28)
    count = 7_826_559
    upper_bits = m+(v*U).bit_length()
    print("Product size bounds, decimal TB", count*m/8e12, count*upper_bits/8e12)


def width(m, B, U):
    X = B*U+1
    M = int(fmpz(X*U**3-1).root(5))+1
    assert (M-1)**5 < X*U**3 <= M**5
    assert B % (1 << m) == 0 and B >> m & 1 and B % 3 == 1
    assert B*U < 1 << (2*m)
    assert M >= max(8, U) and B >= 4*M*M and M*M < 1 << m
    upper = isqrt(8*M*B)+1 + isqrt(M**3)//4+1 + 2*M
    assert upper < 1 << m
    return M


def start(B, M, r):
    return isqrt(4*r*B)-(isqrt(M-1)+1)


def last_block(M, r):
    """Ceiling of sqrt(M/r)/4, including the exact-square boundary."""
    return isqrt((M-1)//(16*r))+1


def large_exponents(B, M, *, mirror=False):
    for c in range(1, 2*M+1):
        for b in range(1, 2*M//c+1):
            r = c*b
            first = c*B+b-start(B, M, r)
            for j in range(-1 if mirror else 0, last_block(M, r)+1):
                yield first-j*M


def root_product(ring, roots):
    if len(roots) == 1:
        return ring([-roots[0], 1])
    middle = len(roots)//2
    return root_product(ring, roots[:middle])*root_product(ring, roots[middle:])


def blind_product(modulus, B, M, direct, *, multipliers=()):
    """Only the aggregate modulus and public parameters enter the products."""
    roots = [pow(3, s, modulus) for s in range(M)]
    F = root_product(fmpz_mod_poly_ctx(modulus), roots)
    count = 0
    products = []
    lists = [range(M, M*M+1, M), large_exponents(B, M, mirror=bool(multipliers))]
    if multipliers:
        lists.append(B*v - 1 - j*M for v in multipliers for j in range(M))
    for exponents in lists:
        product = 1
        for block in batched(exponents, M):
            points = [pow(3, e, modulus) for e in block]
            values = F.multipoint_evaluate(points)
            for point, value in zip(points, values, strict=True):
                if direct:
                    assert int(value) == prod(point-root for root in roots) % modulus
                product = product*int(value) % modulus
            count += len(block)
        products.append(product)
    return count, products


def blind_check(m, v, size):
    B = v << m
    M = width(m, B, 6*size-5)
    numbers = [1+B*(6*i+1) for i in range(size)]
    count, (small, large) = blind_product(prod(numbers), B, M, direct=m == 16)
    print("Blind m, v, M, giant count", m, v, M, count)
    for n in numbers:
        first, second = gcd(small, n), gcd(large, n)
        prime = bool(fmpz(n).is_prime())
        assert (first == second == 1) == prime == (pow(3, (n-1)//2, n) == n-1)
        if m == 16:
            units = sum(gcd(x, n) == 1 for x in range(n//6+1, n//3+1))
            assert units % 2 == prime
        if n == 95_996_814_032_897:
            assert first == 1 and second > 1
        print("n, small gcd, large gcd, prime", n, first, second, prime)


def large_witness(B, M, u, p, q):
    limit = isqrt(M*p//(u*q))
    for a in range(1, limit+1):
        b = (2*a*q+p)//(2*p)
        if abs(a*q-b*p)*(limit+1) <= p:
            break
    else:
        raise AssertionError("missing rational approximation")
    c = a*u
    r = c*b
    assert 1 <= r <= 2*M
    initial = start(B, M, r)
    j, s = divmod(a*q+b*p-a-initial, M)
    assert 0 <= j <= last_block(M, r)
    E = c*B+b-initial-j*M
    assert E-s == (p-1)*(a*q-b)
    assert pow(3, E, p) == pow(3, s, p)
    return j


def witness_checks(m):
    primes = small = large = later = 0
    for v in range(1, 18_000, 6):
        B = v << m
        M = width(m, B, 7)
        for u in (1, 7):
            n = 1+B*u
            p = min(int(t) for t, _ in fmpz(n).factor())
            assert n % p == 0 and fmpz(p).is_prime()
            assert (pow(3, (n-1)//2, n) == n-1) == (p == n)
            if p == n:
                primes += 1
            elif p <= M*M:
                j = (p-2)//M+1
                s = j*M-(p-1)
                assert 1 <= j <= M and 0 <= s < M
                assert pow(3, j*M, p) == pow(3, s, p)
                small += 1
            else:
                q = n//p
                assert p < q and fmpz(q).is_prime()
                later += large_witness(B, M, u, p, q) > 0
                large += 1
    assert primes and small and later
    print("Witness m, primes, small, large, large with j > 0", m, primes, small, large, later)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    ctx.threads = 1
    target_size()
    blind_check(16, 1, 3)
    blind_check(20, 1, 3)
    blind_check(32, 3193, 2)
    witness_checks(32)
    witness_checks(38)
