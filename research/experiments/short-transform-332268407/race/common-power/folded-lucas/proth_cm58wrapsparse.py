"""Thresholds and reduced checks for sparse Gaussian representations of a center."""

from itertools import product
from math import gcd
from time import process_time

from flint import ctx, fmpz, fmpz_mat

from proth_cm58wrapcenter import FIRST, M, SIZE


def bound(d, b, c_bits):
    gap = 2*b+c_bits+(d*d-1).bit_length()
    return d*(1 << (d-1))*gap


def thresholds():
    largest = FIRST+6*(SIZE-1)
    width = (29*largest**2).bit_length()
    assert width == 63 and 29**5 <= largest < 29**6
    assert M == 31*10_715_897 and fmpz(10_715_897).is_prime()
    assert all(gcd(2*M, v) == 1 for v in range(1, 12, 2))
    print("Maximum s, C, width", largest, 29*largest**2, width)
    for b in (0, 8, 32, 64, 128, 256, 512, 1024, 4096, 65536):
        d = 1
        while bound(d+1, b, width) < M:
            d += 1
        assert bound(d, b, width) < M <= bound(d+1, b, width)
        print("b, excluded terms, two thresholds", b, d, bound(d, b, width),
              bound(d+1, b, width))


def two_terms():
    """Normalize the first exponent to zero and exhaust both coefficient disks."""
    c = 29
    disk = [(x, y) for x, y in product(range(-4, 5), repeat=2) if 0 < x*x+y*y <= 16]
    limit = bound(2, 2, c.bit_length())
    total = covered = hits = roots = 0
    last = None
    for m in range(1, limit+11):
        n = 1+(c << m)
        for e in range(m):
            for x, y in disk:
                for z, w in disk:
                    a = x+(z << e)
                    b_coord = y+(w << e)
                    total += 1
                    covered += int(m > limit)
                    if (a*a+b_coord*b_coord) % n or (a % n == 0 and b_coord % n == 0):
                        continue
                    hits += 1
                    assert m <= limit
                    if gcd(b_coord, n) == 1:
                        root = a*pow(b_coord, -1, n) % n
                        assert root*root % n == n-1
                        roots += 1
                        last = m, n, x, y, z, w, e, root
    assert last is not None and covered > 0
    print("Two terms, bound, total, covered, nontrivial norm zeros, unit roots",
          limit, total, covered, hits, roots)
    print("Last root example: m n x y z w e root", last)


def three_terms():
    """The only mixed-axis unit pattern reduces to (1 ± 2^a) + i 2^b."""
    c = 29
    limit = bound(3, 0, c.bit_length())
    total = covered = hits = 0
    for m in range(1, limit+13):
        n = 1+(c << m)
        residues = {(1 << (2*j)) % n for j in range(m)}
        for a in range(m):
            for sign in (-1, 1):
                value = 1+sign*(1 << a)
                if -value*value % n in residues:
                    hits += 1
                    assert m <= limit
                total += m
                if m > limit:
                    covered += m
    print("Three terms, bound, total, covered, matching real coordinates",
          limit, total, covered, hits)


def small_minors():
    """The deleted-column determinant can actually attain the row bound."""
    for rank in range(1, 19):
        # Comparing the pair (i,i) with (rank,rank) gives 2 times an incidence row.
        rows = [[2*int(i == j) for j in range(rank)] for i in range(rank)]
        assert fmpz_mat(rows).det() == 2**rank
    # Two incidence rows per comparison on four variables, dropping the fourth.
    row_set = set()
    for i, j, k, l in product(range(4), repeat=4):
        row_set.add(tuple((i == a)+(j == a)-(k == a)-(l == a) for a in range(3)))
    largest = 0
    for a, b, c in product(row_set, repeat=3):
        determinant = (a[0]*(b[1]*c[2]-b[2]*c[1]) + a[1]*(b[2]*c[0]-b[0]*c[2])
                       + a[2]*(b[0]*c[1]-b[1]*c[0]))
        largest = max(largest, abs(determinant))
    assert largest == 8
    print("Three-row minors examined, maximum", len(row_set)**3, largest)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    thresholds()
    two_terms()
    three_terms()
    small_minors()
    print("CPU", process_time()-start)
