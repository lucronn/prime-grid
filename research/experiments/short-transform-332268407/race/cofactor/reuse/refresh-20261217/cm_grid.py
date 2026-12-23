"""Generate and verify every square of the polarized lattice diagram for a small CM case."""

from math import isqrt
from time import perf_counter, process_time

from flint import ctx, fmpz, fmpz_mat

from cm_chain import require


def identity(size):
    return fmpz_mat([[int(j == k) for j in range(size)] for k in range(size)])


SIZE = 24
BASE = identity(SIZE)
ONE = identity(4)
ZERO = ONE*0


def blocks(rows):
    return fmpz_mat(4*len(rows), 4*len(rows[0]),
                    [v for row in rows for i in range(4) for block in row
                     for v in (block[i, 0], block[i, 1], block[i, 2], block[i, 3])])


def order(r):
    """Left multiplication on 1,i,(1+i*pi)/2,(i+pi)/2. Gram uses reduced trace."""
    change = fmpz_mat([[2, 0, 1, 0], [0, 2, 0, 1], [0, 0, 0, 1], [0, 0, 1, 0]])
    back, denom = change.inv().numer_denom()
    imag = fmpz_mat([[0, -1, 0, 0], [1, 0, 0, 0], [0, 0, 0, -1], [0, 0, 1, 0]])
    pi = fmpz_mat([[0, 0, -r, 0], [0, 0, 0, r], [1, 0, 0, 0], [0, -1, 0, 0]])
    weight = fmpz_mat([[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, r, 0], [0, 0, 0, r]])
    imag = (back*imag*change)/denom
    pi = (back*pi*change)/denom
    gram = (change.transpose()*weight*change)/2
    require(gram.det() == r*r and imag*pi == -pi*imag, "bad order")
    require(imag*imag == -ONE and pi*pi == -r*ONE, "bad endomorphisms")
    return imag, pi, gram


def four_squares(n):
    for a in range(isqrt(n), -1, -1):
        leftover = n-a*a
        for b in range(isqrt(leftover), -1, -1):
            rest = leftover-b*b
            for c in range(isqrt(rest), -1, -1):
                d = isqrt(rest-c*c)
                if c*c+d*d == rest:
                    return a, b, c, d
    raise ArithmeticError("no decomposition")


def swap(sign):
    rows = [[ONE if j == k else ZERO for j in range(6)] for k in range(6)]
    rows[0][0] = rows[2][2] = ZERO
    rows[0][2] = rows[2][0] = -sign*ONE
    return blocks(rows)


def data(p, coefficients):
    q = 1 << p
    r = {11: 23, 29: 1103}.get(p, q-1)
    require(r % 8 == 7 and fmpz(r).is_prime(), "need a control prime")
    imag, pi, gram = order(r)
    form = blocks([[gram if j == k else ZERO for j in range(6)] for k in range(6)])
    scalar, real, coeff = coefficients
    twist = (real*ONE+coeff*imag)*pi
    require(scalar*scalar*ONE-twist*twist == q*ONE, "wrong map norm")
    require(scalar % r == 1, "wrong differential")
    a, b, c, d = four_squares(q-1)
    u, v = a*ONE+b*imag, c*ONE+d*imag
    bu, bv = a*ONE-b*imag, c*ONE-d*imag
    x = scalar*ONE
    g = blocks([[x, twist, ZERO, ZERO, ZERO, ZERO],
                [twist, x, ZERO, ZERO, ZERO, ZERO],
                [ZERO, ZERO, ONE, ZERO, -u, bv],
                [ZERO, ZERO, ZERO, ONE, -v, -bu],
                [ZERO, ZERO, bu, bv, ONE, ZERO],
                [ZERO, ZERO, -v, u, ZERO, ONE]])
    dual, denominator = (g.inv()*q).numer_denom()
    require(denominator == 1, "nonintegral dual")
    require(g.transpose()*form == form*dual, "wrong adjoint")
    left, right = swap(-1), swap(1)
    z = g*right*dual
    # The third component of G(e1+e3) is 1. Solve the one congruence for W.
    row = blocks([[ONE, ZERO, ONE, ZERO, ZERO, ZERO]])*dual
    rows = BASE.tolist()
    for i in range(4):
        rows[8+i] = [-row[i, j] if j//4 != 2 else q*int(j == 8+i) for j in range(SIZE)]
    w = fmpz_mat(rows)
    require((row*w)/q == blocks([[ZERO, ZERO, ONE, ZERO, ZERO, ZERO]]), "wrong W")
    return g, left*g, z, w, form, right*dual, right*dual*left


def lattice(generators):
    """Hermite basis for a sum of column lattices."""
    rows = []
    for gen in generators:
        rows.extend(gen.transpose().entries())
    matrix = fmpz_mat(len(rows)//SIZE, SIZE, rows).hnf()
    return fmpz_mat(SIZE, SIZE, matrix.entries()[:SIZE*SIZE]).transpose()


def edge(outer_inverse, inner):
    """Inclusion from inner to outer in the two local bases."""
    num, denom = outer_inverse
    return (num*inner)/denom


def vertices(p, x, y, z, w, gram):
    """Generate one row at a time. Each cell uses the previous row and left neighbor."""
    old = []
    determinant = gram.det()
    for i in range(p+1):
        line = []
        for j in range(p+1):
            high, low = max(i, j), min(i, j)
            branch = x if i >= j else y
            basis = lattice((z, branch*(1 << low), w*(1 << high), BASE*(1 << (i+j))))
            require(basis.det() == 1 << (12*(i+j)), "wrong index")
            local = (basis.transpose()*gram*basis)/(1 << (i+j))
            require(local.det() == determinant, "bad polarization")
            inv = basis.inv().numer_denom()
            across = edge(line[j-1], basis) if j else None
            down = edge(old[j], basis) if i else None
            line.append(inv)
            mark = None
            if (i, j) in ((p, 0), (0, p), (p, p)):
                corner = z if i == j else (x if i else y)
                mark = edge(inv, corner)
            yield i, j, local, across, down, mark
        old = line


def verify_edge(outer_form, inner_form, arrow):
    require(arrow.transpose()*outer_form*arrow == 2*inner_form, "wrong edge form")
    require(abs(arrow.det()) == 1 << 12, "wrong edge index")
    # Containment of the doubled outer lattice in the inner lattice.
    _, denominator = arrow.inv().numer_denom()
    require(denominator == 2, "wrong kernel exponent")


def grid(p, coefficients, damage=False):
    x, y, z, w, form, tail_x, tail_y = data(p, coefficients)
    old = []
    line = []
    count = 0
    peak = 0
    check_cpu = 0.0
    top = bottom = left = right = BASE
    for i, j, local, across, down, mark in vertices(p, x, y, z, w, form):
        started = process_time()
        if j == 0:
            old, line = line, []
        if mark is not None:
            require(abs(mark.det()) == 1 and mark.transpose()*local*mark == form,
                    "corner isomorphism")
            if i == j:
                end = mark
            elif i:
                at_x = mark
            else:
                at_y = mark
        if damage and (i, j) == (p//2, p//2):
            # The sign preserves the kernel, degree and polarization separately.
            down = -down
        if j:
            verify_edge(line[j-1][0], local, across)
            if i == 0:
                top = top*across
            if i == p:
                bottom = bottom*across
        if i:
            verify_edge(old[j][0], local, down)
            if j == 0:
                left = left*down
            if j == p:
                right = right*down
        if i and j:
            require(old[j][1]*down == line[j-1][2]*across, "square failed")
            count += 1
        line.append((local, across, down))
        peak = max(peak, len(old)+len(line))
        check_cpu += process_time()-started
    started = process_time()
    require(left*at_x == x and top*at_y == y, "wrong initial paths")
    require(bottom*end == at_x*tail_x and right*end == at_y*tail_y,
            "wrong final paths")
    require(count == p*p, "incomplete disk")
    return count, peak, check_cpu+process_time()-started


def benchmark(p, coefficients):
    start_cpu = process_time()
    start_wall = perf_counter()
    count, live, verify = grid(p, coefficients)
    cpu = process_time()-start_cpu
    elapsed = perf_counter()-start_wall
    print(f"p={p:2d} cells={count:4d} edges={2*p*(p+1):4d} live={live:2d} "
          f"CPU={cpu:.4f}s verify={verify:.4f}s wall={elapsed:.4f}s", flush=True)


def reject(coefficients, damage):
    try:
        grid(11, coefficients, damage)
    except (ArithmeticError, ValueError) as error:
        expected = "square failed" if damage else "wrong index"
        require(str(error) == expected, "unexpected rejection")
        print("rejected", coefficients, "changed sign" if damage else "wrong trace",
              str(error), flush=True)
        return
    raise AssertionError("accepted an invalid proof")


def main():
    ctx.threads = 1
    cofactors = {11: (1, 5, 8), 29: (1, 521, 464)}
    for p in (3, 5, 7, 11, 13, 17, 19, 29, 31):
        benchmark(p, cofactors.get(p, (1, 1, 0)))
    reject((-45, 1, 0), False)
    reject((1, 5, 8), True)


if __name__ == "__main__":
    main()
