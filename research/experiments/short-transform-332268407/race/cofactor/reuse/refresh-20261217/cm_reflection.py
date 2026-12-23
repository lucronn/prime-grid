"""Check the six-fold reflection criterion on all 170 degree-2048 cyclic returns."""

from collections import Counter
from math import isqrt

from flint import ctx, fmpz_mat

from cm_chain import C, P, require
from cm_lift import quaternion_counts


DEGREE = 1 << P
PRECISION = 2*(P+2)+4
MOD = 1 << PRECISION
ONE = fmpz_mat([[1, 0], [0, 1]])
ZERO = ONE*0
I = fmpz_mat([[0, -1], [1, 0]])


def blocks(rows):
    size = 2*len(rows)
    return fmpz_mat(size, size, [block[i, j] for row in rows for i in range(2)
                                 for block in row for j in range(2)])


def diagonal(first, second):
    width = first.nrows()
    height = second.nrows()
    return fmpz_mat([row + [0]*height for row in first.tolist()] +
                    [[0]*width + row for row in second.tolist()])


def scalar(matrix, factor):
    return all(matrix[i, j] == (factor if i == j else 0)
               for i in range(matrix.nrows()) for j in range(matrix.ncols()))


def zero_mod(matrix):
    return all(x % MOD == 0 for x in matrix)


def symplectic_dual(matrix):
    pairing = blocks([[I if j == k else ZERO for j in range(6)] for k in range(6)])
    return -pairing*matrix.transpose()*pairing


def reflection(sign):
    # I-aa^* for a=e1+sign*e3, so e1 and e3 interchange up to sign.
    rows = [[ONE if j == k else ZERO for j in range(6)] for k in range(6)]
    rows[0][0] = rows[2][2] = ZERO
    rows[0][2] = rows[2][0] = -sign*ONE
    return blocks(rows)


def reference():
    # 45^2+3^2+3^2+2^2 = 2^11-1.
    u, v = 45*ONE+3*I, 3*ONE+2*I
    bu, bv = u.transpose(), v.transpose()
    result = blocks([[ONE, ZERO, -u, bv],
                     [ZERO, ONE, -v, -bu],
                     [bu, bv, ONE, ZERO],
                     [-v, u, ZERO, ONE]])
    require(scalar(result.transpose()*result, DEGREE), "Gaussian block")
    return result


def frobenius():
    # pi = [[0,s],[s,0]], with s^2 = -23 in Z_2. Lift one spare bit.
    s = 1
    for bit in range(3, PRECISION+1):
        if ((s*s+C) >> bit) & 1:
            s += 1 << (bit-1)
    require((s*s+C) % (2*MOD) == 0, "2-adic square root")
    return fmpz_mat([[0, s], [s, 0]])


def cyclic_returns():
    cap = 4*DEGREE
    bound, small = isqrt(cap), isqrt(cap//C)
    for a in range(-bound, bound+1):
        if (a-2) % C:
            continue
        for b in range(-bound, bound+1):
            if b % C:
                continue
            for c in range(-small, small+1):
                for d in range(-small, small+1):
                    if a*a+b*b+C*(c*c+d*d) != cap:
                        continue
                    if (a-d) % 2 or (b-c) % 2:
                        continue
                    if a%2 == b%2 == 0 and (a-d)%4 == (b-c)%4 == 0:
                        continue
                    yield a, b, c, d


def spectrum(matrix):
    reduced = fmpz_mat(12, 12, [x % MOD for x in matrix])
    smith = reduced.snf()
    values = []
    for j in range(12):
        entry = int(smith[j, j])
        require(entry != 0 and entry % MOD != 0, "insufficient Smith precision")
        values.append((entry & -entry).bit_length()-1)
    return tuple(values)


def main():
    ctx.threads = 1
    pi = frobenius()
    left, right = reflection(-1), reflection(1)
    require(scalar(left*left, 1) and scalar(right*right, 1), 'bad reflections')
    ref = reference()
    seen, spectra = Counter(), Counter()
    for a, b, c, d in cyclic_returns():
        seen[-b, a-b] += 1
        # H diag(F,F^dual) H has diagonal tr(F) and off-diagonal 2F-tr(F).
        skew = b*I+(c*ONE+d*I)*pi
        w = diagonal(blocks([[a*ONE, skew], [skew, a*ONE]]), 2*ref)
        dual = symplectic_dual(w)
        require(zero_mod(dual*w-4*DEGREE*left*left), "wrong multiplier")
        first = w*right*dual
        second = dual*left*w
        matches = zero_mod(first*left-left*first)
        require(matches == (a == 2), "trace test")
        content = 2 if a%2 == 0 else 0
        opposite = 2*(P+2)-content
        expected = (content,)*2 + (P+2,)*8 + (opposite,)*2
        require(spectrum(first) == spectrum(second) == expected, "Smith spectrum")
        spectra[opposite-content] += 1

    require(seen == quaternion_counts() and sum(seen.values()) == 170, "missing maps")
    print("all, trace two, both identities", sum(seen.values()),
          sum(count for (s, t), count in seen.items() if t-s == 2), seen[0, 2])
    print("opposite distances and counts", sorted(spectra.items()))
    p = 332_196_427
    for diameter in (1, 2, 4, 16):
        cells = ((p-2)**2 + diameter**2-1)//diameter**2
        print("diameter, minimum cells", diameter, cells)


if __name__ == "__main__":
    main()
