"""Two rank obstructions to producing the word-field determinant coefficients."""
from collections import Counter, defaultdict
from math import comb, gcd
from time import process_time

from flint import arb, ctx, fmpz, nmod_mat

from grid_parallel_sqprune import Q, ZETA


def scales():
    log2, log3, log5, log10 = (arb(i).log() for i in (2, 3, 5, 10))
    split = 166_096_408
    crossing = 35_766_915
    assert 2*(crossing-1)*log5 < split*log2 < 2*crossing*log5
    ternary = 104_795_165*log3
    assert 2*ternary < 332_192_817*log2
    assert 2**26*log5+log2 < min(ternary, split*log2)
    for degree, exponent in ((crossing, 50_000_001), (2**26, 93_814_165)):
        assert degree*log5 < split*log2
        digits = (2*degree*log5+(arb(4)/5).log())/log10
        assert exponent < digits < exponent+1
        print("Degree, lower rank log10", degree, float(digits))


def matrix_rows(n, block, coefficients):
    """Flatten x=u+Bh, y=v+Bg with (u,v) as row and (h,g) as column."""
    rows = defaultdict(dict)
    for x in range(n):
        h, u = divmod(x, block)
        y = x
        for c in coefficients:
            if c:
                g, v = divmod(y, block)
                row = rows[u, v]
                col = h, g
                value = (row.get(col, 0)+c) % Q
                if value:
                    row[col] = value
                else:
                    row.pop(col, None)
            y = 5*y % n
    return rows


def sparse_rank(rows):
    """Sparse row elimination over the 64-bit spectral field."""
    pivots = {}
    for entries in sorted(rows.values(), key=len):
        row = entries.copy()
        while row:
            col = min(row)
            if col not in pivots:
                inverse = pow(row[col], -1, Q)
                pivots[col] = {j: v*inverse % Q for j, v in row.items()}
                break
            factor = row[col]
            for j, value in pivots[col].items():
                updated = (row.get(j, 0)-factor*value) % Q
                if updated:
                    row[j] = updated
                else:
                    row.pop(j, None)
    return len(pivots)


def dense_rank(n, block, coefficients):
    """Independent FLINT elimination, forming each power by direct arithmetic."""
    count = (n-1)//block+1
    matrix = nmod_mat(block**2, count**2, Q)
    for k, c in enumerate(coefficients):
        for x in range(n):
            y = pow(5, k, n)*x % n
            i = x % block + block*(y % block)
            j = x//block + count*(y//block)
            matrix[i, j] = (int(matrix[i, j])+c) % Q
    return matrix.rank()


def tests(n, block, degree):
    m = 5**degree
    assert m <= block and block*block <= n and gcd(n, 10) == 1
    mono = [0]*degree+[1]
    square = [(-1)**k*comb(degree, k)*pow(ZETA, degree-k, Q) % Q
              for k in range(degree+1)]
    geometric = [pow(ZETA, degree-k, Q) for k in range(degree+1)]
    derivative = [(degree+1-k)*c % Q for k, c in enumerate(geometric)]
    ranks = []
    for coefficients in (mono, square, geometric, derivative):
        rows = matrix_rows(n, block, coefficients)
        rank = sparse_rank(rows)
        if n <= 1153:
            assert rank == dense_rank(n, block, coefficients)
        if coefficients == mono:
            assert m*m <= rank <= m*m+3*m
            if n % block == 1 and 2*m <= block:
                assert rank == m*m+m
            freq = Counter(col for row in rows.values() for col in row)
            assert max(map(len, rows.values())) <= (n-1)//(block*m)+1
            assert max(freq.values()) <= 2*((block-1)//m+1)
        assert rank >= m*m-(m*m-1)//24-3*(m-1)//4
        ranks.append(rank)
    print("N, B, m, ranks for power, shift, geometric, derivative", n, block, degree, ranks)


def column(n):
    """A multiplicative-character column of the adjugate at a simple root."""
    assert fmpz(n).is_prime()
    d = (n-1) & (1-n)
    root = pow(ZETA, 2**59//d, Q)
    step = pow(root, -1, Q)
    values = [0]*n
    x, y = 1, 1
    for i in range(1, n):
        assert values[x] == 0
        values[x] = y
        x, y = 5*x % n, y*step % Q
    assert x == y == 1
    assert all(values[2*i % n] == values[2]*v % Q for i, v in enumerate(values))
    if n <= 97:
        # Direct cofactor calculation, independent of the permutation walk.
        matrix = nmod_mat(n, n, Q)
        for i in range(n):
            matrix[i, i] = root
            matrix[5*i % n, i] -= 1
        cofactors = []
        for i in range(n):
            minor = nmod_mat([[int(matrix[r, c]) for c in range(n) if c != i]
                              for r in range(n) if r != 1], Q)
            cofactors.append((-1)**(1+i)*int(minor.det()) % Q)
        assert cofactors[1] and cofactors == [cofactors[1]*v % Q for v in values]
    # A linear recurrence of order k would give dependent columns.
    k = (n-1)//3
    hankel = nmod_mat([values[i:i+k+1] for i in range(n-k)], Q)
    assert hankel.rank() == k+1
    print("Prime, root order, independent Hankel columns", n, d, k+1)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertion checks")
    ctx.prec = 144
    ctx.threads = 1
    start = process_time()
    scales()
    for args in ((97, 8, 1), (577, 16, 1), (1153, 32, 2), (2917, 32, 2),
                 (4097, 64, 2), (13123, 81, 2), (16417, 128, 3)):
        tests(*args)
    for size in (37, 97, 193, 257, 577, 1153, 2917):
        column(size)
    print("CPU seconds", round(process_time()-start, 4))
