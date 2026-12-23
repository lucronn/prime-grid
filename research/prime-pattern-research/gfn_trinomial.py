"""Selected-root sign ranks and ideal-support checks for rotated quadratics."""

from collections import Counter
from itertools import combinations, permutations, product

from flint import fmpz, fmpz_poly
from gmpy2 import jacobi


def sign_row(p, order, k):
    size = order*k
    y = pow(3, (p-1)//size, p)
    assert pow(y, size//2, p) == p-1 and jacobi(y, p) == 1
    root = pow(y, k, p)
    units = [pow(root, i, p) for i in range(order)]
    first = [v*y % p for v in units]
    second = [v*y % p for v in first]
    third = [v*y % p for v in second]
    linear = [jacobi(1-v, p) for v in first]
    cubic = [jacobi(1-v, p) for v in third]
    signs = [jacobi(1-v, p) for v in units[1:order//2:2]]
    signs += linear + [jacobi(1-v, p) for v in second[1::2]] + cubic
    for b, value in enumerate(first):
        line = [jacobi(1+value+w, p) for w in second]
        assert line[2*b % order]*linear[b] == cubic[3*b % order]
        for c, sign in enumerate(line):
            if sign == 0:
                print("Vanishing p y R b c", p, y, root, b, c)
        signs.extend(line)
    if 0 in signs:
        return None
    # Place a constant bit above every sign for the affine control.
    row = 1
    for sign in signs:
        row = (row << 1) | int(sign < 0)
    return row


def insert(row, basis):
    while row:
        top = row.bit_length()-1
        if top not in basis:
            basis[top] = row
            break
        row ^= basis[top]


def rank_trial(order, k):
    columns = order**2 + 11*order//4
    basis, affine = {}, {}
    rows = skipped = 0
    for p in range(2*order*k+1, 2**40, 2*order*k):
        if p % 3 != 2 or not fmpz(p).is_prime():
            continue
        row = sign_row(p, order, k)
        if row is None:
            skipped += 1
            continue
        assert row.bit_length() == columns+1
        insert(row, affine)
        insert(row ^ (1 << columns), basis)
        rows += 1
        if rows == columns+48:
            break
    else:
        raise ArithmeticError("selected-root pool exhausted")
    print("J K rows zeros columns rank affine peak", order, k, rows, skipped,
          columns, len(basis), len(affine), p)
    assert len(basis) == columns-order and len(affine) == len(basis)+1
    return rows, rows*columns, rows*order


def determinant(matrix):
    total = fmpz_poly()
    for perm in permutations(range(4)):
        inv = sum(a > b for a, b in combinations(perm, 2))
        term = (-1)**inv
        for row, column in zip(matrix, perm, strict=True):
            term *= row[column]
        total += term
    return total


def ideal_support(order):
    x = fmpz_poly([0, 1])
    phi = x**(order//2)+1
    roots = [x**i % phi for i in range(order)]
    quadratics = [(u, v) for u in roots for v in roots]
    peak = pairs = 0
    for (u, v), (t, s) in combinations(quadratics, 2):
        mat = ((v, u, 1, 0), (0, v, u, 1), (s, t, 1, 0), (0, s, t, 1))
        res = ((v-s)**2 - (v*t-u*s)*(u-t)) % phi
        assert determinant(mat) % phi == res
        norm = abs(int(phi.resultant(res)))
        assert 0 < norm <= 9**(order//2)
        peak = max(peak, norm)
        pairs += 1
    print("Resultant J pairs peak bound", order, pairs, peak, 9**(order//2))


def reduced_norms(order):
    x = fmpz_poly([0, 1])
    half = order//2
    phi = x**half+1
    roots = [x**i % phi for i in range(order)]
    cases = Counter()
    peak = 0
    for u, v, a in product(range(order), repeat=3):
        if 0 in (u, v, (u-v) % order):
            continue
        ratio, z = roots[u], roots[v]
        r = (z+roots[-v]-2+roots[a]*(1-ratio)*(1-roots[u-v])) % phi
        if v == half:
            if 2*u % order == half:
                cases["remove two"] += 1
                assert all(c % 2 == 0 for c in r.coeffs())
                r = r//2
            elif a in (0, half) or (a+2*u) % half == 0:
                cases["lower field"] += 1
                assert all(r[i] == 0 for i in range(1, half, 2))
                lower = fmpz_poly([int(r[i]) for i in range(0, half, 2)])
                norm = abs(int((x**(half//2)+1).resultant(lower)))
                assert 0 < norm <= 6**(half//2) and phi.resultant(r) == norm**2
                peak = max(peak, norm)
                continue
            else:
                cases["opposite quadratic"] += 1
                assert sum(c*c for c in r.coeffs()) <= 18
        elif half in (u, (u-v) % order):
            if u != half:
                a = (a+2*u-v) % order
            assert r == (z+roots[-v]-2+2*roots[a]*(1+roots[-v])) % phi
            if 2*v % order == half:
                cases["order four"] += 1
                assert all(c % 2 == 0 for c in r.coeffs())
                r = r//2
            else:
                cases["opposite linear"] += 1
                assert sum(c*c for c in r.coeffs()) <= 18
        else:
            cases["triangle"] += 1
        norm = abs(int(phi.resultant(r)))
        assert 0 < norm <= 18**(order//4)
        peak = max(peak, norm)
    print("Normalized J n peak bound cases", order, sum(cases.values()), peak,
          18**(order//4), dict(cases))


def obstruction(order, k):
    # Reduce in the actual power basis, including all wraps.
    x = fmpz_poly([0, 1])
    size = order*k
    phi = x**(size//2)+1
    roots = [x**(k*i) % phi for i in range(order)]
    ordinary = exceptional = first_order = 0
    for b, u in enumerate(roots):
        t = u*x
        for c, v in enumerate(roots):
            f = 1+t+v*x**2
            reflected = 1+roots[c-b]*x+v*x**2
            h = f*reflected % phi
            assert h[0] % 2
            odd = any(h[i] % 2 for i in range(1, h.degree()+1, 2))
            if c == 2*b % order:
                assert not odd and (f*(1-t) - (1-t**3)) % phi == 0
                ordinary += 1
            elif c == (2*b+order//2) % order:
                assert not odd
                q = 1+t+t**2
                delta = -t-3*t**2-t**3
                assert (h-q**2-2*delta) % phi == 0
                residue = delta % (x**(size//4)+1)
                assert any(residue[i] % 2 for i in range(1, residue.degree()+1, 2))
                exceptional += 1
            else:
                assert odd
                first_order += 1
    print("Obstruction J K ordinary exceptional generic", order, k, ordinary, exceptional, first_order)


def main():
    for order in (4, 8):
        ideal_support(order)
    for order in (8, 16, 32):
        reduced_norms(order)
    totals = [0, 0, 0]
    for order in (4, 8, 16, 32):
        obstruction(order, 8)
        for ratio in (4, 8, 16, 32):
            measured = rank_trial(order, ratio*order)
            for i, value in enumerate(measured):
                totals[i] += value
    print("Totals rows signs identities", *totals)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable rank and ideal assertions")
    main()
