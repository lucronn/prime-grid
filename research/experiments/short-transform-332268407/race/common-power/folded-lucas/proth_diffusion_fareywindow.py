"""A single integer lattice for a progression of quadratic moduli and varying centers."""

from itertools import combinations
from random import Random
from time import process_time

from flint import ctx, fmpz_mat, fmpz_poly

from proth_diffusion_fareypool import U


def matrix(a, coef, D, K, bound, x):
    """Coordinates are s^i z^j in blocks of increasing j. The first two columns
    are free coordinates 1 and s in the pivot calculation.
    """
    d = len(coef)-1
    assert a > 0 and 0 <= d < D and D >= 2 and K >= 1
    scales = [bound**i*x**j for j in range(K+1) for i in range(D+1)]
    rows = []

    def shifted(i, j, poly, add_z=False):
        offset = i+(D+1)*j
        row = [0]*len(scales)
        for h, v in enumerate(poly):
            row[offset+h] = v*scales[offset+h]
        if add_z:
            row[offset+D+1] = scales[offset+D+1]
        rows.append(row)

    for i in range(D-1):
        shifted(i, 0, (1, 0, a))
    for j in range(1, K+1):
        for i in range(D-d+1):
            shifted(i, j-1, coef, True)
        for i in range(D-d-1, D-1):
            shifted(i, j, (1, 0, a))
    return fmpz_mat(rows), scales


def small_minors():
    """Compare every maximal minor with formal reduction at s² = -1/a."""
    rng = Random(31122026)
    count = trials = 0
    s = fmpz_poly([0, 1])
    for D in range(2, 6):
        for d in range(D):
            for K in (1, 2, 3):
                a = rng.randrange(7, 100)
                coef = [rng.randrange(1, 1000) for _ in range(d+1)]
                center = fmpz_poly(coef)
                m, weights = matrix(a, coef, D, K, 3, 4)
                r = m.nrows()
                rows = m.tolist()
                pivot = a**(D-1+d*K)
                scaled = 1
                for w in weights:
                    scaled *= w
                den = a**((D+d*K)//2)
                normals = []
                for j in range(K+1):
                    for i in range(D+1):
                        f = s**i*(-center)**j
                        v = [0, 0]
                        for h, t in enumerate(f.coeffs()):
                            v[h % 2] += t*(den//((-a)**(h//2)))
                        normals.append(v)
                for i, j in combinations(range(r+2), 2):
                    u, v = normals[i], normals[j]
                    predicted = pivot*abs(u[0]*v[1]-u[1]*v[0])*scaled
                    sub = fmpz_mat([[z for h, z in enumerate(row) if h != i and h != j]
                                    for row in rows])
                    actual = abs(sub.det())*den**2*weights[i]*weights[j]
                    assert predicted == actual
                    count += 1
                trials += 1
    print("small lattices, all maximal minors", trials, count)


def pilot():
    a = 29 << 511
    degree, bound, x = 12, 32, 256
    rng = Random(120521)
    coef = [rng.randrange(a), rng.randrange(a)]
    mat, weights = matrix(a, coef, degree, 2, bound, x)
    rows = mat.lll(gram="approx").tolist()
    n = fmpz_poly([1, 0, a])
    c = fmpz_poly(coef)
    short = 0
    for row in rows:
        assert all(v % w == 0 for v, w in zip(row, weights))
        if sum(abs(v) for v in row)**2 >= a:
            continue
        short += 1
        vals = [int(v)//w for v, w in zip(row, weights)]
        p, q, r = [fmpz_poly(vals[j*(degree+1):(j+1)*(degree+1)]) for j in range(3)]
        assert not (p-q*c+r*c*c) % n
    print("pilot rank, certified rows", mat.nrows(), short)


def radius(degree, center_degree):
    # Log2 costs rounded up term by term. Use K=2 and S<2^29.
    r = 3*(degree+1)-2
    bits = 2*U+1+5
    log_cols = (r+2).bit_length()
    det = (degree-1+2*center_degree+4)*bits
    det += (r+2)*degree*29//2
    det += 1+log_cols
    cost = det+r*((r-1+3)//4+(log_cols+1)//2)
    return (166_096_417*r-cost)//(r+2)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    small_minors()
    pilot()
    for degree in (10, 16, 32, 64, 128):
        print("degree, rank, positive radius bits or zero", degree, 3*degree+1,
              [max(0, radius(degree, d)) for d in (1, 2, 5)])
    print("internal CPU seconds", round(process_time()-start, 6))


