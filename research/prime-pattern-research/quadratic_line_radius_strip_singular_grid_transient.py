"""Certify a polynomial on all residual directions of the paired operator."""

from functools import reduce
from operator import xor

from quadratic_line_radius_strip_singular_grid_nineform import SIGNS, log_table, residue_rows, scaled


def pair_edges(cubic):
    logs = log_table(8)
    states = [(1, 3), (1, 11), (5, 11)]
    ternary = range(3) if cubic else range(1)
    size = len(ternary)**2
    edges = []
    for X, S in states:
        base = logs[(1+14*X+2*S) % 32]
        for r in ternary:
            for v in ternary:
                row = []
                for e in SIGNS:
                    c = 1-2*e*X
                    a = 3+2*e*X
                    for h in SIGNS:
                        b = 3*c+2*h*S
                        g = c-2*h*S
                        dest = (a*pow(g, -1, 8) % 8, b*pow(g, -1, 16) % 16)
                        exponent = logs[(g+14*a+2*b) % 32]-base
                        index = size*states.index(dest)
                        phase = 0
                        if cubic:
                            r1 = (1-e*r) % 3
                            index += 3*r1+(r1+e*h*v) % 3
                            phase = r1+1
                        row.append((index, phase, exponent, e < 0))
                edges.append(row)
    return edges


def projection(cubic):
    """M on levels zero and one, keeping four z coefficients of each output."""
    edges = pair_edges(cubic)
    size = len(edges)//3

    def apply(vector):
        raw = []
        for row in edges:
            total = sign = 0
            for index, phase, exponent, negative in row:
                a, b = vector[index % size]
                da, db = vector[index]
                u = scaled(a ^ (da << 4), phase, exponent)
                total ^= u
                sign ^= scaled(b ^ (db << 4), phase, exponent)
                if negative:
                    sign ^= u << 4  # t0=z^2 delta
            raw.append((total, sign))
        result = []
        for i, (a, b) in enumerate(raw):
            if i >= size:
                c, d = raw[i % size]
                a, b = a ^ c, b ^ d
                assert (a | b) & 15 == 0
                a, b = a >> 4, b >> 4
            result.append((a & 255, b & 255))
        return result

    def reduced(vector):
        first = apply(vector)
        if cubic:
            third = apply(apply(first))
            first = [(a ^ c, b ^ d) for (a, b), (c, d) in zip(first, third)]
        assert all((a | b) & 15 == 0 for a, b in first)
        return tuple((a >> 4, b >> 4) for a, b in first)

    columns = []
    for i in range(len(edges)):
        if cubic and i % 3 == 2:
            continue
        column = [(0, 0)]*len(edges)
        column[i] = (1, 0)
        if cubic:
            column[i-i % 3+2] = (1, 0)
        columns.append(tuple(column))
    return reduced, tuple(columns)


def certify(cubic):
    reduced, columns = projection(cubic)
    seen, unsigned = {}, {}
    while columns not in seen:
        plain = tuple(tuple(a for a, _ in column) for column in columns)
        unsigned.setdefault(plain, len(seen))
        seen[columns] = len(seen)
        columns = tuple(reduced(column) for column in columns)
        assert len(seen) <= 96
    start = seen[columns]
    period = len(seen)-start
    print("Cubic, columns, preperiod, period", cubic, len(columns), start, period)
    print("Distinct unsigned powers", len(unsigned))
    assert len(unsigned) == (7 if cubic else 2)
    assert list(unsigned.values())[-1] == len(unsigned)-1
    plain = tuple(tuple(a for a, _ in column) for column in columns)
    assert unsigned[plain] == 1
    assert start == 1 and period == (6 if cubic else 2)
    return list(seen)[1:]


def trivial_scalar(powers):
    """Read the normalized rank-one scalar to one more pair of coefficients."""
    first = powers[0]
    constant = [[(a & 3, b & 3) for a, b in column] for column in first]
    print("Trivial constant matrix by columns", constant)
    assert constant == [[(int(i == j == 0), 0) for j in range(3)] for i in range(3)]
    assert [[a for a, _ in col] for col in first] == [[a for a, _ in col] for col in powers[1]]
    edges = pair_edges(False)

    def advance(vector):
        raw = []
        for row in edges:
            total = 0
            for index, _, exponent, _ in row:
                value = vector[0] ^ (vector[index] << 2)
                for step in (1, 2, 4):
                    if exponent & step:
                        value ^= value << step
                total ^= value
            raw.append(total)
        assert raw[0] & 3 == 0 and all((v ^ raw[0]) & 15 == 0 for v in raw)
        return [raw[0] >> 2 & 15] + [(v ^ raw[0]) >> 4 & 15 for v in raw[1:]]

    second = advance(advance([1, 0, 0]))
    third = advance(second)
    print("Trivial normalized second and third powers, first column", second, third)
    assert second[0] & 1
    assert third[0] == (second[0] ^ (second[0] << 2)) & 15


def annihilator(powers, modulus):
    packed = []
    for t in range(7):
        bits = 0
        for orbit in powers:
            for column in orbit[t % len(orbit)]:
                for a, b in column:
                    bits = (bits << 8) | ((a & modulus) << 4) | (b & modulus)
        packed.append(bits)
    for mask in range(1, 128, 2):
        if not reduce(xor, [x for i, x in enumerate(packed) if (mask >> i) & 1]):
            return [j for j in range(7) if (mask >> j) & 1]
    raise AssertionError("Period bound failed")


def full_cells(width):
    N = width//16
    s = 4*N
    mask = (1 << width)-1
    rows = residue_rows(width, width+s+4)

    def move(word, step):
        return ((word << step) & mask) ^ (word >> (width-step))

    def word(k, sign, color):
        J = sign ^ (((k+1)//2+k+1) % 2)
        return rows[k][3*J+(color+k-1) % 3]

    def difference(k, sign, color):
        return word(k, sign, color) ^ word(k+s, sign, color)

    last, checks, no_earlier, no_projection, no_correction = 0, 0, 0, 0, 0
    for K in range(10*N+2, width+5):
        for sign in range(2):
            for color in range(3):
                d = difference(K, sign, color)
                center = difference(K-s, sign, color)
                earlier = difference(K-2*s, sign, color)
                other = difference(K-2*s, sign, color+1) ^ difference(K-2*s, sign, color+2)
                partial = d ^ center ^ move(center, s)
                error = partial ^ other ^ move(other, 2*s)
                if error:
                    last = K
                if K < 14*N+2:
                    continue
                assert not error
                if K > width:
                    assert not d
                    continue
                checks += width
                no_correction += d.bit_count()
                no_earlier += partial.bit_count()
                no_projection += (partial ^ earlier ^ move(earlier, 2*s)).bit_count()
    assert no_correction and no_earlier and no_projection
    print("Width, last failure, checked, omit all, omit earliest, omit projection",
          width, last, checks, no_correction, no_earlier, no_projection)

    last = plain_last = count = 0
    for K in range(s+1, width+1):
        for sign in range(2):
            late = reduce(xor, (word(K, sign, color) for color in range(3)))
            early = reduce(xor, (word(K-s, sign, color) for color in range(3)))
            if late != move(early, s) ^ move(early, 2*s):
                last = K
            if late != early ^ move(early, s):
                plain_last = K
            if K >= 8*N+1:
                count += width
    print("Uncolored checked, last failure with / without scalar", count, last, plain_last)
    assert last == 8*N-1 and plain_last == 12*N-1


if __name__ == "__main__":
    other, cubic = [certify(cubic) for cubic in (False, True)]
    trivial_scalar(other)
    for mask in (3, 15):
        relations = [annihilator(powers, mask) for powers in ([other], [cubic], [other, cubic])]
        print("Sign included, modulus, trivial / cubic / joint", mask, relations)
        if mask == 15:
            assert relations == [[0, 2], [0, 2, 4], [0, 6]]
    for width in (32, 64, 128, 256):
        full_cells(width)
