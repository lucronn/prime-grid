"""Move the deleted factor to n//2, and compare every admissible folded width."""

from collections import Counter
from math import gcd, isqrt, prod
from time import process_time

from flint import ctx, fmpz


def endpoints(k, h):
    assert 1 <= h < 4*k and h % 2 == 1
    return (10*k+1-h)//2, (10*k+1+h)//2


def divide(bits, step, mask):
    """Multiply by the binary geometric series, with a finite cutoff."""
    while step < mask.bit_length():
        bits ^= (bits << step) & mask
        step *= 2
    return bits


def bit(bits, k):
    return 0 if k < 0 else (bits >> k) & 1


def triangular_prefix(t):
    """Number of triangular numbers below t, starting at zero."""
    return (isqrt(8*t-7)+1)//2


def triangular_pair(n, m, residues):
    return sum(triangular_prefix(m*n+2*rho) for rho in residues) % 2


def pentagonal(limit):
    word = 1
    j = 1
    while j*(3*j-1)//2 <= limit:
        for t in (j*(3*j-1)//2, j*(3*j+1)//2):
            if t <= limit:
                word ^= 1 << t
        j += 1
    return word


def direct(n):
    """Literal ordinary product with the half endpoint removed."""
    bits = 1
    for j in range(1, n//2):
        bits ^= bits << j
    return bits


def diagonals(n, stats):
    """Compare Euler tails to the triangular and rational expansion at each m."""
    k = (n-1)//16
    N = 8*k
    limit = (2*k-2)*N+8*k
    mask = (1 << (limit+1))-1
    F = [pentagonal(limit)]
    for b in range(1, 2*k-1):
        F.append(divide(F[-1], b, mask))
    denominators = [0]
    combined = 0
    reciprocal = 1
    r = 1
    while r*(r+5)//2 <= limit:
        reciprocal = divide(reciprocal, r, mask)
        current = divide(reciprocal, 2*r-1, mask)
        denominators.append(current)
        reduced = divide(current, N+r, mask)
        combined ^= (reduced << (r*(r+5)//2)) & mask
        r += 1
    product = direct(n)
    for h in range(1, 4*k, 2):
        residues = endpoints(k, h)
        total = tail = 0
        for m in range(2*k-1):
            initial = rational = 0
            for rho in residues:
                for b in range(m % 2, 2*k-1-m, 2):
                    initial ^= bit(F[b], m*N+rho+(m+b)//2)
                for r in range(1, len(denominators)):
                    index = m*(N+r)+rho-(2*r-1)*k-r*(r+1)//2
                    if index >= 0:
                        assert r <= 4*m+3
                        rational ^= bit(denominators[r], index)
            assert initial == rational ^ triangular_pair(n, m, residues)
            total ^= initial
            tail ^= rational
            stats["diagonals"] += 1
        assert tail == sum(bit(combined, (2*k-2)*N+k+rho) for rho in residues) % 2
        folded = sum(bit(product, w*n+rho) for w in range(k) for rho in residues) % 2
        assert total == folded
        stats["folded sums"] += 1


def arithmetic(n, stats):
    """Independent checks via cyclic products, square roots and prime factors."""
    k = (n-1)//16
    factors = [(int(p), e) for p, e in fmpz(n).factor()]
    g = n//prod(p for p, _ in factors)
    root_parity = bytearray(n)
    for a in range(1, (n+1)//2):
        root_parity[a*a % n] ^= 1
    direct_poly = direct(n) if n <= 800 else None
    units, triangles, active = 0, 1, 1
    zero_profile = True
    for d in range(1, 8*k-1, 2):
        units ^= int(gcd(d, n) == g)
        triangles ^= root_parity[d] ^ root_parity[-d]
        for p, e in factors:
            if p % 4 == 1 or d % (n//p**e):
                continue
            value = d
            valuation = 0
            while value % p == 0:
                value //= p
                valuation += 1
            assert valuation < e
            active ^= int(valuation % 2 == 0)
        if d % 4 != 1:
            continue
        h = (d+1)//2
        residues = endpoints(k, h)
        assert active == triangles
        if n <= 800:
            tri = sum(triangular_pair(n, m, residues) for m in range(2*k-1)) % 2
            assert triangles == tri
            assert units == sum(bit(direct_poly, w*n+residues[0])
                                for w in range(2*k)) % 2
        if h == (n+1)//6:
            assert units == (len(factors) == 1)
            assert triangles == (1+sum((e+1)//2 for p, e in factors if p % 12 == 7)) % 2
        if h == 1 or h == 4*k-1:
            assert units == (g == 1)
            if h == 4*k-1:
                assert triangles == (1+sum((e+1)//2 for p, e in factors if p % 8 == 3)) % 2
        zero_profile &= units == triangles
        stats["widths"] += 1
    exceptional = len(factors) == 2 and all(p % 4 == 3 for p, _ in factors)
    assert zero_profile == (g == 1 and (len(factors) == 1 or exceptional))
    stats["zero profiles"] += zero_profile
    stats["denominators"] += 1
    stats["repeated"] += g != 1


def collision():
    u = 147
    for i, expected in ((41_398_581, False), (41_398_654, True)):
        n = 1+(58 << (2*u))*(3073+6*i)**2
        assert n.bit_length() == 356
        assert bool(fmpz(n).is_prime()) == expected
        assert (pow(3, (n-1)//2, n) == n-1) == expected
        if not expected:
            p = 33_556_111
            q, rem = divmod(n, p)
            assert rem == 0 and q > p > 2**25 and p % 4 == q % 4 == 3
            assert fmpz(p).is_prime() and fmpz(q).is_prime()
        print("Zero rational profile", u, i, n.bit_length(), expected)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    stats = Counter()
    for n in range(17, 402, 48):
        diagonals(n, stats)
    for n in range(17, 5000, 48):
        arithmetic(n, stats)
    arithmetic(31*37*83, stats)
    print(dict(stats))
    collision()
    print("Total CPU seconds", process_time()-start)
