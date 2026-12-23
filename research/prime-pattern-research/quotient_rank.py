"""Determinant norms for signed roots with two independent bit-block tables."""

from collections import Counter
from itertools import combinations, product
from math import comb

from cubic_lift import determinant
from dyadic import N_BITS
from signed_matrix import determinant as det2
from structure import primes_through


def rank(rows, prime):
    basis = {}
    for row in rows:
        v = list(row)
        for i in range(len(v)):
            if not v[i] % prime:
                continue
            if i in basis:
                v = [(x-v[i]*y) % prime for x, y in zip(v, basis[i])]
            else:
                inv = pow(v[i], -1, prime)
                basis[i] = [x*inv % prime for x in v]
                break
    return len(basis)


def selected(pairs, prime):
    """Find a minimal tight set and independent coordinate projections."""
    for size in range(1, len(pairs)+1):
        for chosen in combinations(range(len(pairs)), size):
            rows = [v for i in chosen for v in pairs[i]]
            if rank(rows, prime) > size:
                continue
            assert rank(rows, prime) == size
            for cols in combinations(range(len(rows[0])), size):
                projection = [tuple(row[j] for j in cols) for row in rows]
                if rank(projection, prime) != size:
                    continue
                coefficients = {}
                for bits in product(range(2), repeat=size):
                    matrix = [projection[2*i+bit] for i, bit in enumerate(bits)]
                    if size == 1:
                        det = matrix[0][0]
                    elif size == 2:
                        det = det2(*matrix)
                    else:
                        det = determinant(matrix)
                    if det % prime:
                        indices = tuple(i for i, b in enumerate(bits) if b)
                        coefficients[indices] = (-1)**sum(bits)*det % prime
                assert coefficients
                return chosen, coefficients
    raise AssertionError("insufficient rows")


def selection_grid():
    vectors = [v for v in product(range(3), repeat=2) if any(v)]
    counts = Counter()
    for a, b, c, d in product(vectors, repeat=4):
        chosen, coefficients = selected(((a, b), (c, d)), 3)
        if len(chosen) == 2:
            assert any(det2(x, y) % 3 for x, y in product((a, b), (c, d)))
        counts[len(chosen)] += 1
    print("tight selection ranks", dict(counts))


def base_root(t, p):
    # p = 3 mod 4. All four signed roots are base_root times 1, i, -1, -i.
    return pow(t, (p+1)//4, p)


def specialized_norm(coeffs, roots, p):
    terms = [(idx, value) for idx, value in coeffs.items()]
    for j, root in enumerate(roots):
        terms = [(idx, v*root % p if j in idx else v) for idx, v in terms]
    real, imag = 1, 0
    for phases in product(range(4), repeat=len(roots)):
        parts = [0]*4
        for idx, value in terms:
            parts[sum(phases[i] for i in idx) % 4] += value
        u, v = parts[0]-parts[2], parts[1]-parts[3]
        real, imag = (real*u-imag*v) % p, (real*v+imag*u) % p
    assert imag == 0
    return real


def polynomial_degree(values, p):
    degree = -1
    while any(values):
        degree += 1
        values = [(y-x) % p for x, y in zip(values, values[1:])]
    return degree


def affine_rows():
    return tuple(((i*i, 1, 0), (i, 0, 1)) for i in range(3))


def squares():
    p = 127
    rows = [
        (((2,), (1,)),),
        (((1, 0), (0, 1)),)*2,
        (((1, 0), (2, 1)), ((3, 1), (1, 2))),
        (((1, 0, 0), (0, 1, 0)), ((2, 1, 0), (1, 1, 0)), ((0, 0, 1), (1, 2, 3))),
        (((1, 0, 0), (2, 0, 0)), ((1, 1, 0), (0, 0, 1)), ((1, 0, 2), (0, 1, 0))),
        affine_rows(),
        (((1, 2, 3), (1, 4, 5)), ((2, 3, 5), (7, 11, 1)), ((3, 1, 4), (5, 1, 9)))
    ]
    for pairs in rows:
        chosen, coeffs = selected(pairs, p)
        limit = 2*max(map(len, coeffs))*4**(len(chosen)-1)
        values = []
        common = 0
        for y in range(p):
            roots = [base_root(i+y, p) for i in chosen]
            value = specialized_norm(coeffs, roots, p)
            values.append(value)
            if 0 in roots:
                continue
            for signs in product((-1, 1), repeat=len(chosen)):
                system = []
                for i, sign, root in zip(chosen, signs, roots):
                    a, b = pairs[i]
                    system.append([(u-sign*root*v) % p for u, v in zip(a, b)])
                if rank(system, p) < len(chosen):
                    assert value == 0
                    common += 1
                    break
        degree = polynomial_degree(values, p)
        assert 0 <= degree <= limit < p and values.count(0) <= degree
        print("rows, subset, norm degree, bound, zeros, base dependence",
              len(pairs), chosen, degree, limit, values.count(0), common)
    chosen, coeffs = selected(rows[1], p)
    assert all(specialized_norm(coeffs, [base_root(y, p)]*2, p) == 0 for y in range(p))
    print("repeated offset zero norm", p)


def trace_grid():
    p = next(p for p in primes_through(50_000) if p > 46_656 and p % 24 == 7)
    s = pow(-3, (p+1)//4, p)
    pivot = next(x for x in range(2, p) if pow(x, (p-1)//3, p) != 1)
    values = [set() for _ in range(p)]
    for w in range(1, p):
        u = (w+pow(w, -1, p)) % p
        z = pow(w, 6, p)
        for j in (0, 1, -1):
            ratio = z*pow(pivot, j, p) % p
            for b in (ratio, p-ratio):
                if b == p-1:
                    continue
                t = (b-1)*pow(s*(b+1), -1, p) % p
                assert ((1-t*s)*b-1-t*s) % p == 0
                assert ((u**3-3*u)**2-2-z-pow(z, -1, p)) % p == 0
                values[t].add(u)
    assert sum(not row for row in values) == 2
    chosen, coeffs = selected(affine_rows(), p)
    assert len(chosen) == 3
    hits = 0
    for y in range(p):
        first, second, third = (values[(y+i) % p] for i in range(3))
        for u, v in product(first, second):
            # For rows (i^2-i*lambda_i, 1, -lambda_i) solve det=0 for lambda_2.
            coeff = (1+v-2*u) % p
            rhs = ((1-v)*u+4*(v-u)) % p
            if coeff:
                w = rhs*pow(coeff, -1, p) % p
                if w not in third:
                    continue
            elif rhs or not third:
                continue
            else:
                w = next(iter(third))
            assert rank([(0, 1, -u), (1-v, 1, -v), (4-2*w, 1, -w)], p) < 3
            hits += 1
            break
    assert hits <= 3*36**3//3
    print("torus prime, pivot, trace cardinalities, determinant hits", p, pivot,
          dict(Counter(map(len, values))), hits)


def ceil_log(value):
    return (value-1).bit_length()


def bits(r, d, width=N_BITS, root_bits=7):
    # Padding to a full word costs <2. The two density terms cost another factor 2.
    first = r-ceil_log(d)
    second = (width-r-ceil_log(d))//d-root_bits
    return min(first, second)-2


def dimension(r, degree):
    return 1+2*sum(comb(r, j) for j in range(min(r+1, degree)))


def budgets():
    for degree in range(1, 7):
        low, high = 1, N_BITS//2
        while low+1 < high:
            r = (low+high)//2
            d = dimension(r, degree)
            if r-ceil_log(d) < (N_BITS-r-ceil_log(d))//d-7:
                low = r
            else:
                high = r
        exponent, r, d = max((bits(r, dimension(r, degree)), r, dimension(r, degree))
                             for r in range(max(1, low-3), high+4))
        print("bit degree, row bits, dimension, suppression bits", degree, r, d, exponent)
        assert exponent >= 28
    for d in (3, 256, 65536, 1_000_000):
        r = N_BITS//(d+1)+ceil_log(d)
        print("dimension, row bits, suppression", d, r, bits(r, d))
    for d in (2, 3, 4, 5):
        best = max((bits(r, d, 192, 2)+1-ceil_log(13400), r) for r in range(1, 192))
        print("192-bit weighted square, dimension, suppression and split", d, best)


if __name__ == "__main__":
    selection_grid()
    squares()
    trace_grid()
    budgets()
