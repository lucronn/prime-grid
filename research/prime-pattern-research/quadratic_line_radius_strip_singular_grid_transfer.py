"""Paired cubic-character transfer on weighted sign histories, in characteristic two."""

from itertools import product

MUL = ((0, 0, 0, 0), (0, 1, 2, 3), (0, 2, 3, 1), (0, 3, 1, 2))
XI = (1, 2, 3)


def free_ranks():
    """Binary ranks of the first six powers on reachable triples modulo nine."""
    points = [(2, 3, 1)]
    index = {points[0]: 0}
    branches = []
    for a, b, c in points:
        pair = []
        for delta in (1, -1):
            child = (2*b % 9, (3*c+delta*a) % 9, (c-delta*a) % 9)
            if child not in index:
                index[child] = len(points)
                points.append(child)
            pair.append(index[child])
        branches.append(pair)
    rows = [1 << i for i in range(len(points))]
    ranks = []
    while len(ranks) < 2 or ranks[-1] != ranks[-2]:
        pivots = {}
        for row in rows:
            while row and row.bit_length() in pivots:
                row ^= pivots[row.bit_length()]
            if row:
                pivots[row.bit_length()] = row
        ranks.append(len(pivots))
        rows = [rows[i] ^ rows[j] for i, j in branches]
    print("Free ranks", ranks)


def projective(history, bits):
    """Last sign at the low bit. Extend into the past by positive signs."""
    q = 1 << bits
    u, v = 1, 3
    for j in reversed(range(bits)):
        sign = 1-2*((history >> j) & 1)
        inv = pow(1-2*sign*u, -1, q)
        u, v = v*inv % q, (4*inv-1) % q
    return u, v


def exponent(unit, width):
    """Discrete coordinate of an odd square in the cyclic group modulo 8*width."""
    value = unit*unit
    return next(j for j in range(width) if (pow(9, j, 8*width)-value) % (8*width) == 0)


def matrix(depth, precision):
    """Layers of the transfer in the z^length-weighted indicator basis."""
    words = 1 << depth
    size = 9*words
    layers = [[[0]*size for _ in range(size)] for _ in range(precision)]
    width = 1 << (depth+precision).bit_length()
    for x in range(words):
        length = x.bit_length()
        for sample in ([x, x ^ (1 << (length-1))] if x else [0]):
            u, v = projective(sample, width.bit_length()+2)
            for e, h in product((1, -1), repeat=2):
                next_word = sample*4+int(e < 0)*2+int(h < 0)
                power = exponent(1-2*e*u-2*h*v, width)
                for r, b in product(range(3), repeat=2):
                    nr = (1-e*r) % 3
                    nb = (nr+e*h*b) % 3
                    out = x*9+r*3+b
                    for m in range(depth+1):
                        tap = next_word % (1 << m)
                        if tap.bit_length() != m:
                            continue
                        column = tap*9+nr*3+nb
                        for i, layer in enumerate(layers):
                            j = i+length-m
                            if j >= 0 and j & power == j:
                                layer[out][column] ^= XI[(nr+1) % 3]
    return layers


def axpy(dst, scalar, src):
    times = MUL[scalar]
    for j, value in enumerate(src):
        dst[j] ^= times[value]


def matmul(left, right, precision):
    size = len(left[0])
    values = [[[0]*size for _ in range(size)] for _ in range(precision)]
    for i in range(precision):
        for j in range(precision-i):
            out = values[i+j]
            for target, row in zip(out, left[i]):
                for a, other in zip(row, right[j]):
                    if a:
                        axpy(target, a, other)
    return values


def vector(mat, v):
    out = [0]*len(v)
    for i, row in enumerate(mat):
        for a, b in zip(row, v):
            out[i] ^= MUL[a][b]
    return out


def basis(rows):
    pivots = {}
    for initial in rows:
        row = list(initial)
        for i in reversed(range(len(row))):
            if not row[i]:
                continue
            if i in pivots:
                axpy(row, row[i], pivots[i])
            else:
                inv = MUL[row[i]].index(1)
                pivots[i] = [MUL[inv][x] for x in row]
                break
    return list(pivots.values())


def remainder(M, prec):
    P = M
    for _ in range((prec-1).bit_length()):
        P = matmul(P, P, prec)
    A = matmul(M, P, prec)
    return [[[u ^ v for u, v in zip(x, y)] for x, y in zip(X, Y)] for X, Y in zip(A, M)]


def zero_sum(M):
    """Restrict each triple f(r,b) to (f0, f1, f0+f1)."""
    result = []
    for layer in M:
        block = [[row[j] ^ row[j//3*3+2] for j in range(len(row)) if j % 3 != 2]
                 for row in layer]
        assert all(x ^ y == z for i in range(0, len(block), 3)
                   for x, y, z in zip(*block[i:i+3]))
        result.append([row for i, row in enumerate(block) if i % 3 != 2])
    return result


def lattice_certificate():
    full = matrix(2, 3)
    for reduced in (False, True):
        M = zero_sum(full) if reduced else full
        assert matmul(M, M, 1)[0] == M[0]
        C = remainder(M, 3)
        assert not basis(C[0])
        image = basis(zip(*C[1]))
        double = basis(vector(C[1], v) for v in image)
        enlarged = basis(image+[vector(C[2], v) for v in image])
        print('Zero sum, ranks M and C, C1 square, enlarged span', reduced,
              [len(basis(layer)) for layer in M], [len(basis(layer)) for layer in C],
              len(double), len(enlarged))
        if reduced:
            assert len(image) == len(enlarged) == 2 and not double
        else:
            assert double


def rotate(x, amount, width):
    return ((x << amount) | (x >> (width-amount))) & ((1 << width)-1)


def translate(x, width):
    """Coefficients under z <-> 1+z, using the binary Pascal triangle."""
    output = 0
    for j in range(width):
        if x >> j & 1:
            i = j
            while i:
                output ^= 1 << i
                i = (i-1) & j
            output ^= 1
    return output


def ordinary_unit(width):
    # Start on the constant function [r != 0, b != 0] and use cyclic
    # coordinates. Compute two consecutive powers and divide after projection.
    words = width//2
    table = []
    for history in range(words):
        u, v = projective(history, width.bit_length()+2)
        branches = []
        for e, h in product((1, -1), repeat=2):
            shift = exponent(1-2*e*u-2*h*v, width)
            dest = (4*history+2*int(e < 0)+int(h < 0)) % words
            branches.append((e, h, shift, 9*dest))
        for r, b in product(range(3), repeat=2):
            row = []
            for e, h, shift, dest in branches:
                nr = (1-e*r) % 3
                nb = (nr+e*h*b) % 3
                row.append((dest+nr*3+nb, (nr+1) % 3, shift))
            table.append(row)
    vec = [(int(i % 9 in (4, 5, 7, 8)), 0) for i in range(9*words)]
    for j in range(width+1):
        out = []
        for row in table:
            a = b = 0
            for src, phase, shift in row:
                x, y = vec[src]
                if phase == 1:
                    x, y = y, x ^ y
                if phase == 2:
                    x, y = x ^ y, x
                a ^= rotate(x, shift, width)
                b ^= rotate(y, shift, width)
            out.append((a, b))
        if j == width:
            break
        vec = out
    v0, v1 = (translate(x, width) for x in vec[4])
    u0, u1 = (translate(x, width) for x in out[4])
    assert v0 & 1 and not v1 & 1
    ratio = 0
    for i in range(width):
        assert not (u1 >> i & 1)
        if u0 >> i & 1:
            u0 ^= v0 << i
            u1 ^= v1 << i
            ratio |= 1 << i
    assert ratio % 512 == 257
    return ratio


def shifts(unit, width, multiplier):
    """Frobenius for a power of two, in the Y=1+z basis."""
    assert multiplier.bit_count() == 1
    length = width//multiplier
    assert 1 <= length <= 128
    short = translate(unit % (1 << length), length)
    return [i*multiplier for i in range(length) if short >> i & 1]


def direct_tables(width, last):
    """Direct CRT projection of the signed tree, independent of the Fourier states."""
    modulus = 9*4*width
    lookup = {pow(9, i, 8*width): i for i in range(width)}
    states = {(2, 3, 1)}
    tables = [None]
    for k in range(1, last+1):
        row = [0]*6
        norm = pow(4, 1-k, 9)
        following = set()
        for a, b, c in states:
            for v in (a, -a):
                w = b+v
                index = (w*w*norm % 9)//3+3*(w % 12 in (1, 11))
                row[index] ^= 1 << lookup[w*w % (8*width)]
                child = (2*b % modulus, (3*c+v) % modulus, (c-v) % modulus)
                if child in following:
                    following.remove(child)
                else:
                    following.add(child)
        states = following
        tables.append(row)
    return tables


def check_transport(unit):
    comparisons = period_failures = shift_failures = 0
    for width in (2, 4, 8, 16, 32):
        start = width+2*(width.bit_length()+2)+6
        rows = direct_tables(width, start+11)
        for m in (2, 4):
            if m > width:
                continue
            offsets = shifts(unit, width, m)
            for k in range(start, start+4):
                for before, after in zip(rows[k], rows[k+2*m]):
                    expected = 0
                    for offset in offsets:
                        expected ^= rotate(before, offset, width)
                    assert expected == after
                    comparisons += 1
                    shift_failures += all(rotate(before, i, width) != after for i in range(width))
        for k in range(start, start+4):
            for j in range(3):
                old = rows[k][j] ^ rows[k][j+3]
                new = rows[k+2][j] ^ rows[k+2][j+3]
                period_failures += old != new
    assert shift_failures and period_failures
    print('Joint checks, failed pure translations, failed unsigned period two',
          comparisons, shift_failures, period_failures)


if __name__ == '__main__':
    free_ranks()
    lattice_certificate()
    unit = ordinary_unit(128)
    print('Unit degrees', [i for i in range(128) if unit >> i & 1])
    check_transport(unit)
