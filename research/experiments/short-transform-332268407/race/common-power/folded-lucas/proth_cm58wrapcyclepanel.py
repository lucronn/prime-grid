"""Check which prime parities can coincide for permutation determinants over F_3."""

from hashlib import sha256
from itertools import product
from math import gcd, lcm
from time import process_time

from flint import arb, ctx, fmpz, nmod_mat, nmod_poly

from proth_cm58wrappartition import FIRST, M
from proth_cm58wrapprefixrank import ARCHIVE, HIGH

X = nmod_poly([0, 1], 3)
PACKED = "14d74e6f9c779150741e0b56addf812dbad87145f86bd4f10befbfa799aad6d8"


def irreducibles(limit):
    for degree in range(1, limit+1):
        for tail in product(range(3), repeat=degree):
            f = nmod_poly([*tail, 1], 3)
            if f.factor()[1] == [(f, 1)]:
                yield f


def cycle_det(f, length):
    """det f(C_length) from the resultant, with the two arguments reversed."""
    sign = -1 if f.degree()*length % 2 else 1
    return sign*int(f.resultant(X.pow_mod(length, f)-1)) % 3


def determinant(cycles, f):
    value = 1
    for length, count in cycles:
        value = value*pow(cycle_det(f, length), count, 3) % 3
    return value


def direct():
    """Independent dense determinants and explicit permutation traversal."""
    tests = 0
    panel = list(irreducibles(3))
    for n in (5, 17, 35, 41, 65):
        for j in range(5):
            multiplier = pow(3, 1 << j, n)
            seen = set()
            cycles = []
            for a in range(n):
                if a in seen:
                    continue
                before = len(seen)
                while a not in seen:
                    seen.add(a)
                    a = multiplier*a % n
                cycles.append((len(seen)-before, 1))
            for f in panel:
                matrix = [[0]*n for _ in range(n)]
                for row in range(n):
                    col = row
                    for coeff in f.coeffs():
                        matrix[row][col] += int(coeff)
                        col = col*multiplier % n
                assert int(nmod_mat(matrix, 3).det()) == determinant(cycles, f)
                tests += 1
    print("Direct matrix checks", tests)


def tensor(left, right):
    return [(lcm(a, b), count_a*count_b*gcd(a, b))
            for a, count_a in left for b, count_b in right]


def split(cycles, j):
    """Cycle list after raising a permutation to 2^j."""
    result = []
    for length, count in cycles:
        copies = gcd(length, 1 << j)
        result.append((length//copies, count*copies))
    return result


def check_split(cycles, m, exponent):
    """Every j >= 1 has only the fixed point left at odd multiplicity.
    The largest supported root order in the panel's exponent is common.
    """
    for j in range(1, m+1):
        top = gcd(1 << (m-j), exponent)
        observed = set()
        odd = []
        for length, count in split(cycles, j):
            observed.add(gcd(length, exponent))
            if count % 2:
                odd.append(length)
        assert top in observed and all(top % order == 0 for order in observed)
        assert odd == [1]


def collision(m, ids, p, order, limit, separator, packed=None):
    """Two private prime labels versus one prime and a semiprime."""
    ns = []
    for i in ids:
        if packed is not None:
            assert packed[i//8] & (1 << (i % 8))
        k = 29*(FIRST+6*i)**2
        assert k < 1 << m
        ns.append(1+(k << m))
    a, b, c = ns
    q, rem = divmod(c, p)
    assert rem == 0 and len({a, b, p, q}) == 4
    assert all(fmpz(n).is_prime() for n in (a, b, p, q))
    assert [pow(3, (n-1)//2, n) == n-1 for n in ns] == [True, True, False]
    if packed is not None:
        assert min(a, b, p, q) > HIGH

    seed = pow(3, (c-1) >> m, p)
    assert pow(seed, order, p) == 1
    for r, _ in fmpz(order).factor():
        assert pow(seed, order//int(r), p) != 1
    assert (p-1) % order == 0 and (p-1)//order % 2
    assert pow(3, (q-1)//2, q) == 1
    exponent = lcm(*(3**d-1 for d in range(1, limit+1)))
    full = 1 << m
    assert gcd(q-1, exponent) == 16
    for degree in range(1, limit+1):
        assert any((order-full*3**r) % (3**degree-1) == 0 for r in range(degree))

    common = [(1, 1), (full, (a-1)//full)]
    left = tensor(common, [(1, 1), (full, (b-1)//full)])
    first = [(1, 1), (order, (p-1)//order)]
    # The actual q order divides (q-1)/2. Two maximal cycles give an
    # upper bound on singularities and preserve all nonsingular signs.
    second = [(1, 1), ((q-1)//2, 2)]
    right = tensor(common, tensor(first, second))
    assert sum(length*count for length, count in left) == a*b
    assert sum(length*count for length, count in right) == a*c
    for cycles in (left, right):
        check_split(cycles, m, exponent)

    checks = 0
    for f in irreducibles(limit):
        assert determinant(left, f) == determinant(right, f)
        # An independent field norm at each of the two critical lengths.
        for length in (full, order):
            value = X.pow_mod(length, f)-1
            norm = value.pow_mod((3**f.degree()-1)//2, f)
            assert int(norm[0]) == cycle_det(f, length)
        checks += 1

    witness = nmod_poly(separator, 3)
    assert witness.degree() == limit+1 and witness.factor()[1] == [(witness, 1)]
    assert gcd(lcm(full, order, q-1), 3**witness.degree()-1) == 2
    values = [determinant(cycles, witness) for cycles in (left, right)]
    assert values[0] != values[1]
    print("M, label bits, exponent, order, irreducibles", m,
          [n.bit_length() for n in ns], exponent, order, checks)
    print("First separating degree, example, two determinants", limit+1, witness, values)


def budget():
    """Bounds for a common panel on unrestricted permutations."""
    limit = 26257
    phi = list(range(limit+1))
    for p in range(2, limit+1):
        if phi[p] == p:
            for j in range(p, limit+1, p):
                phi[j] -= phi[j]//p
    ratio = arb(3).log()/arb(2).log()
    assert sum(phi) == 209571102
    assert 2+limit+sum(phi)*ratio < M
    assert 209590324 < (M-2)/ratio < 209590325
    print("Universal lower bounds, total degree and maximum factor degree",
          209590325, limit+1)

    full = 1 << 16
    exponent = lcm(*(3**r-1 for r in range(1, 5)))
    short = full % (4*exponent)
    assert 0 < short < full and short % 4 == 0
    left = [(1, 1), (full, 2)]
    right = [(1, 1), (full, 1), (short, 1), (2, (full-short)//2)]
    panel = list(irreducibles(4))
    for j in range(17):
        for f in panel:
            assert determinant(split(left, j), f) == determinant(split(right, j), f)
    print("Toy lengths, panel exponent", full, short, exponent)


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 128
    start = process_time()
    direct()
    packed = ARCHIVE.read_bytes()
    assert sha256(packed).hexdigest() == PACKED
    collision(67, (6855346, 6855383, 6865199), 811600721, 23188592,
              4, [1, 0, 0, 0, 2, 1], packed)
    collision(665, (43, 91, 129719), 929, 32, 6, [1, 0, 0, 0, 0, 1, 2, 1])
    budget()
    print("CPU", process_time()-start)
