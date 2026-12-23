"""A short CM point certificate and a shared low-bit norm exclusion."""
from collections import Counter
from itertools import product
from math import gcd, isqrt
from time import process_time

from flint import ctx, fmpz, fmpz_mod_poly_ctx

from grid_proth_companions import hilbert
from proth_binary_interval import LIMIT, POWER, odd_lcm


K = 47_742_164


def bound_bits(M, u, k, d_bits, r_bits, distance_bits):
    """Check the norm exclusion using exponent arithmetic only."""
    g = M-3*k
    delta = 2*k-u-1
    return (g >= 0 and delta >= 0 and 4*k >= M + 6 and u >= k and 2*u >= M
            and 2*g+4+d_bits+1 <= min(k, u+1-k)
            and 2*g+4+d_bits+2+r_bits+delta <= distance_bits)


def full_parameters():
    L = odd_lcm(LIMIT)
    while L % 3 == 0:
        L //= 3
    assert L.bit_length() == 72_614_321
    assert (L*L).bit_length() == 145_228_641
    assert LIMIT < 2**26 and POWER == 186_964_201
    window = int((L >> (K-8)) % 256)
    assert window == 144
    for layer in range(32):
        M = 166_096_420 + layer
        u = (POWER-1)//2 + layer
        assert bound_bits(M, u, K, 27, 13, K-2)
    print("Verified layers, k, L window", 32, K, window)
    print("Supplied point check, operations", K, 5*K)
    print("Ladder bits and doubling count", L.bit_length()-1, (POWER-1)//2)


def double(point, a24, n):
    x, z = point
    aa = (x+z)**2 % n
    bb = (x-z)**2 % n
    diff = aa-bb
    return aa*bb % n, diff*(bb+a24*diff) % n


def add(left, right, base, n):
    x, z = left
    y, w = right
    t = (x+z)*(y-w) % n
    u = (x-z)*(y+w) % n
    return (t+u)**2 % n, base*(t-u)**2 % n


def ladder(base, scalar, a24, n):
    left = (base, 1)
    right = double(left, a24, n)
    for bit in bin(scalar)[3:]:
        both = add(left, right, base, n)
        if bit == "0":
            left, right = double(left, a24, n), both
        else:
            left, right = both, double(right, a24, n)
    return left


def verify_point(n, D, k, A, point):
    """Verify the CM and point conditions given the norm exclusion."""
    disc = (A*A-4) % n
    if gcd(6*disc, n) != 1:
        return False
    j = 256*pow(A*A-3, 3, n)*pow(disc, -1, n) % n
    value = 0
    for c in reversed(hilbert(D, 0)):
        value = (value*j+c) % n
    if value:
        return False
    a24 = (A+2)*pow(4, -1, n) % n
    for _ in range(k):
        point = double(point, a24, n)
    x, z = point
    return x == 0 and gcd(z, n) == 1


def curve(p, D):
    """Construct a Legendre model whose horizontal kernel is at zero."""
    ring = fmpz_mod_poly_ctx(p)
    z = ring.gen()
    H = ring(hilbert(D, 0))
    j = int(H.roots()[0][0])
    for root, _ in ((z+16)**3-j*z).roots():
        edge = int(root)
        target = (edge+256)**3 * pow(edge, -2, p) % p
        if not H(target):
            break
    else:
        raise ArithmeticError("Missing horizontal edge")
    lam = int((16*(1-z)**2-edge*z).roots()[0][0])
    scale = int(fmpz(lam).sqrtmod(p))
    A = -(1+lam)*pow(scale, -1, p) % p
    return lam, scale, A


def generators(p, lam):
    for x in range(2, p):
        if fmpz(x).jacobi(p) == -1 and fmpz((x-1)*(x-lam)).jacobi(p) == -1:
            yield x


def exercise(p, D, u, odd, k, limit):
    lam, scale, A = curve(p, D)
    a24 = (A+2)*pow(4, -1, p) % p
    count = 0
    for x in generators(p, lam):
        base = x*pow(scale, -1, p) % p
        point = ladder(base, odd, a24, p)
        for _ in range(u-k):
            point = double(point, a24, p)
        assert verify_point(p, D, k, A, point)
        assert not verify_point(p, D, k, A, double(point, a24, p))
        count += 1
        if count == limit:
            break
    assert count
    return count


def controls():
    counts = Counter()
    for D in range(10, 1024, 12):
        if any(e != 1 for _, e in fmpz(D).factor()):
            continue
        best = []
        for b in (-1, 0, 1):
            limit = isqrt(D-D*b*b)
            for a in range(-limit, limit+1):
                image = {((a*x-D*b*y) % 2, (b*x+a*y) % 2)
                         for x, y in product(range(2), repeat=2)}
                if image == {(0, 0), (0, 1)}:
                    best.append((a, b))
                counts["norm controls"] += 1
        assert best == [(0, -1), (0, 1)]
        counts["discriminants"] += 1
    for D in (10, 22, 34, 58):
        for u in range(2, 7):
            for b in (1, 5, 7):
                n = 1+D*(b << u)**2
                if n > 25_000 or not fmpz(n).is_prime():
                    continue
                total = exercise(n, D, u, b*(D//2), u, n)
                assert total == (n-1)//4
                counts["small primes"] += 1
                counts["all generators"] += total

    start = 0xB72B5ACAF61A257
    multipliers = [b for b in range(start, start+24, 2) if b % 3]
    for D, b in product((10, 22, 34, 58), multipliers):
        for t in range(32):
            u = 76+t
            n = 1+D*(b << u)**2
            L = b*(D//2)
            M = (n.bit_length()+1)//2
            k = M//3
            distance = min(L % (1 << k), -L % (1 << k))
            assert bound_bits(M, u, k, D.bit_length(), 0, distance.bit_length()-1)
            counts["norm checks"] += 1
            prime = bool(fmpz(n).is_prime())
            assert prime == (pow(3, (n-1)//2, n) == n-1)
            if prime:
                counts["larger primes"] += 1
                counts["larger witnesses"] += exercise(n, D, u, L, k, 4)
                print("Prime control", D, t, n.bit_length(), k)
    assert counts["larger primes"]
    print("Controls", dict(counts))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Verification requires assertions")
    ctx.threads = 1
    start = process_time()
    controls()
    full_parameters()
    print("CPU s", round(process_time()-start, 3))
